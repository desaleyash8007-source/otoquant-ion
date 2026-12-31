// OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
// Portions derived from PECOS, crates/pecos-engines/src/noise/general.rs and noise_rng.rs.
// Copyright 2025 The PECOS Developers. Licensed under the Apache License, Version 2.0; see LICENSES/Apache-2.0.txt and NOTICE.
// Changed: rewritten for this engine by Yash Desale (OtoQuant Labs), 2026.

//! Quantinuum's documented "general" noise model (gate / emission / readout / prep layer),
//! with PECOS `GeneralNoiseModel` semantics (PECOS dev d2157a2, crates/pecos-engines/src/noise/general.rs):
//!  * every 1Q gate: with prob p1 a fault; with prob p1_emission_ratio the fault is an EMISSION:
//!    the gate is REMOVED and a Pauli from the 1Q emission weights is applied (general.rs 1660-1700);
//!    otherwise the gate is applied followed by a Pauli from the 1Q Pauli weights.
//!  * every 2Q gate: same with p2(angle) (sign-aware angle scaling, general.rs 990-1012, 2404-2436),
//!    p2_emission_ratio, 15 two-qubit Pauli weights for both branches (default model: uniform).
//!  * measurement: true outcome then asymmetric flip, P(1|0)=p_meas_0, P(0|1)=p_meas_1.
//!  * reset (PZ): X with prob p_prep after the reset.
//!  * leakage: L in emission models; a leaked qubit skips every gate touching it
//!    (2Q: whole pair, no partner effect); p1/p2 still drawn: emission branch -> seep draw per leaked operand,
//!    Pauli branch -> nothing; leak = PZ + mark (prob leakage_scale, else uniform {I,X,Y,Z}); seep = PZ +
//!    uniform {I,X,Y,Z} + unmark; leaked MZ = 1 then p_meas_1 flip; reset unleaks; prep fault leaks with
//!    prep_leak_ratio else X (general.rs 1597-1700, 1781-1860, 2273-2370; noise_rng.rs random_pauli_or_none).
//!
//! Idle and crosstalk channels are described at their fields in `QtmModel`. Non-Clifford angles are rejected.
//!
//! Exactness: which faults occur in a shot, and their branch, do not depend on the quantum state (also with
//! leakage: PECOS draws them for leaked operands too; a leaked operand's sampled Pauli/emission is unused and
//! a seep draw replaces it, so leakage only ever arises in exact-path shots). So each shot's fault list is sampled first.
//! Shots whose faults are all Paulis run in the bit-packed Pauli-frame engine with exactly those Paulis injected;
//! shots with an emission (a removed gate is not a Pauli) run in a per-shot stabilizer tableau. Both paths realise
//! the same model.
//! Exception (leak_frame, see QtmPlan): an idle leak on an isolated qubit (no non-empty 2Q gate, no reset) does not send the
//! shot to the tableau; the frame path forces that qubit's readouts to 1 (then the p_meas_1 flip) and drops faults on it.

use crate::circuit::{Circuit, G1, Op};
use crate::frame::{Frame, Prim, Tableau, bern_mask, lower, reference_sample};
use crate::rng::{self, Rng};
use rand::RngCore;
use rayon::prelude::*;
use std::f64::consts::PI;
use std::sync::Arc;

mod route;

#[derive(Clone, Debug)]
pub struct QtmModel {
    pub p1: f64,
    pub p2: f64,
    pub p1_emission_ratio: f64,
    pub p2_emission_ratio: f64,
    /// 1Q weights over [X, Y, Z]
    pub w1_pauli: [f64; 3],
    /// 1Q emission weights over [X, Y, Z, L]
    pub w1_em: [f64; 4],
    /// 2Q weights, index k-1 for k in 1..16, Pauli on first qubit = k/4, second = k%4 (I=0,X=1,Y=2,Z=3)
    pub w2_pauli: [f64; 15],
    /// 15 Pauli entries as w2_pauli, then leakage entries in L2_KEYS order (code 4 = L)
    pub w2_em: [f64; 24],
    pub p1_seepage_prob: f64,
    pub p2_seepage_prob: f64,
    pub leakage_scale: f64,
    pub prep_leak_ratio: f64,
    /// Z per idle 2Q-gate round on non-gated qubits, layered schedule
    pub idle_round_p: f64,
    pub max_2q_per_round: usize,
    /// PECOS-expressible: Z on each 2Q operand after the gate (linear family, then sin^2 family)
    pub idle_after_2q_linear_p: f64,
    pub idle_after_2q_sin2_p: f64,
    /// axis weights [X, Y, Z, L]. linear: ONE event w.p. p, axis drawn by
    /// weight (weights must sum to 1). sin^2: each axis independent with prob sin^2(w_a * theta), theta = asin(sqrt(p)).
    /// The default, Z only, is sampled as plain Z flips.
    pub idle_lin_w: [f64; 4],
    pub idle_sin_w: [f64; 4],
    /// scaled sin^2 angle theta (unfolded; set once at parse time; used by the general-axes sampler)
    pub idle_sin_theta: f64,
    /// at each measurement, every other unleaked qubit is measured non-selectively (Z w.p. 1/2) with this prob
    pub meas_crosstalk_p: f64,
    /// opt-in COLLAPSE mode for meas crosstalk (PECOS general.rs L1559-1595, L1189-1205).
    /// xt_on selects it; xt_w[from_state] = weights [stay, flip, leak] (keys 0->0,0->1,0->L / 1->1,1->0,1->L).
    pub xt_on: bool,
    /// meas_crosstalk_batch "run": consecutive Measure ops form ONE simultaneous measurement (one trigger, victims exclude all of them);
    /// default "each": every Measure op triggers separately
    pub xt_run: bool,
    /// meas_crosstalk_prepared "all": every qubit is prepared from the start (PECOS QIS allocation = PZ);
    /// default "reset": prepared = earlier Reset
    pub xt_all: bool,
    /// deliberate bugs for testing the tests, only reachable when built with cargo feature "mutants" (key `_mutant`, 1..=6); 0 = correct
    pub mutant: u8,
    pub xt_w: [[f64; 3]; 2],
    /// PECOS-expressible: at reset, previously prepared qubits measured non-selectively with this prob
    pub prep_crosstalk_p: f64,
    pub p_meas_0: f64,
    pub p_meas_1: f64,
    pub p_prep: f64,
    /// angle scaling: p2*(a|x|^pow+b) for angle<0, p2*(c|x|^pow+d) for angle>0, p2*(b+d)/2 at 0, x=angle/pi
    pub angle_a: f64,
    pub angle_b: f64,
    pub angle_c: f64,
    pub angle_d: f64,
    pub angle_power: f64,
    /// PECOS noiseless_gate: gate types (lower case) whose p1/p2 fault location is silenced
    pub noiseless: Vec<String>,
    /// JSON "exact_leak_shots" (bool, default false): true sends every idle leak to the per-shot tableau (reference route)
    pub exact_leak_shots: bool,
    /// JSON "exact_emission_shots" (bool, default false): true sends every emission to the per-shot tableau (reference
    /// route); false keeps emissions on gates whose removal is a Pauli (e.g. rzz(0), rx(pi), x) in the frame path
    pub exact_emission_shots: bool,
    /// JSON "certificate" (bool, default true): false makes every shot with a removed non-Pauli gate, leak or seep take its
    /// own reference record from a tableau run (check of the certified route)
    pub certificate: bool,
    /// JSON "algebraic_reference" (bool, default true): false gives every shot not covered by the certificate its own noiseless
    /// reference run instead of the algebraic test of the shared one. Same distribution; for checks.
    pub algebraic_reference: bool,
    /// JSON "parity_route" (bool, default true): false sends Pauli-only shots through the frame as well. Same distribution.
    pub parity_route: bool,
}

impl Default for QtmModel {
    fn default() -> Self {
        QtmModel {
            p1: 0.0,
            p2: 0.0,
            p1_emission_ratio: 0.0,
            p2_emission_ratio: 0.0,
            w1_pauli: [1.0 / 3.0; 3],
            w1_em: [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0, 0.0],
            w2_pauli: [1.0 / 15.0; 15],
            w2_em: {
                let mut w = [0.0; 24];
                w[..15].iter_mut().for_each(|x| *x = 1.0 / 15.0);
                w
            },
            p1_seepage_prob: 0.0,
            p2_seepage_prob: 0.0,
            leakage_scale: 1.0,
            prep_leak_ratio: 0.0,
            idle_round_p: 0.0,
            max_2q_per_round: 4,
            idle_after_2q_linear_p: 0.0,
            idle_after_2q_sin2_p: 0.0,
            idle_lin_w: [0.0, 0.0, 1.0, 0.0],
            idle_sin_w: [0.0, 0.0, 1.0, 0.0],
            idle_sin_theta: 0.0,
            meas_crosstalk_p: 0.0,
            xt_on: false,
            xt_run: false,
            xt_all: false,
            mutant: 0,
            xt_w: [[1.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
            prep_crosstalk_p: 0.0,
            p_meas_0: 0.0,
            p_meas_1: 0.0,
            p_prep: 0.0,
            angle_a: 0.0,
            angle_b: 1.0,
            angle_c: 0.0,
            angle_d: 1.0,
            angle_power: 1.0,
            noiseless: vec![],
            exact_leak_shots: false,
            exact_emission_shots: false,
            certificate: true,
            algebraic_reference: true,
            parity_route: true,
        }
    }
}

/// 2Q emission entries containing leakage (w2_em index 15..24); code 4 = L.
const L2_KEYS: [(u8, u8); 9] = [(4, 0), (4, 1), (4, 2), (4, 3), (4, 4), (0, 4), (1, 4), (2, 4), (3, 4)];

fn leg_idx(c: char) -> Result<u8, String> {
    if c == 'L' { Ok(4) } else { pauli_idx(c).map(|i| i as u8) }
}

fn pauli_idx(c: char) -> Result<usize, String> {
    match c {
        'I' => Ok(0),
        'X' => Ok(1),
        'Y' => Ok(2),
        'Z' => Ok(3),
        o => Err(format!("bad Pauli letter {o}")),
    }
}

fn parse_axes(k: &str, val: &serde_json::Value, unit_sum: bool) -> Result<[f64; 4], String> {
    let mut w = [0.0; 4];
    for (pk, pv) in val.as_object().ok_or(format!("{k} must be an object"))? {
        let i = match pk.as_str() {
            "X" => 0,
            "Y" => 1,
            "Z" => 2,
            "L" => 3,
            _ => return Err(format!("{k}: bad axis '{pk}' (X, Y, Z, L only; coherent axes unsupported)")),
        };
        let x = pv.as_f64().ok_or("axis weight must be a number")?;
        if x < 0.0 {
            return Err(format!("{k}: negative weight"));
        }
        w[i] = x;
    }
    let t: f64 = w.iter().sum();
    if !t.is_finite() {
        return Err(format!("{k}: weights sum is not finite"));
    }
    if unit_sum && (t - 1.0).abs() > 1e-5 {
        return Err(format!("{k}: weights must sum to 1 (PECOS panics otherwise), got {t}"));
    }
    if t <= 0.0 {
        return Err(format!("{k}: weights sum to 0"));
    }
    Ok(w)
}

impl QtmModel {
    /// The older per-shot tableau route: asked for by a reference-route key, or a deliberate-bug build.
    fn tableau_route(&self) -> bool {
        self.exact_leak_shots || self.exact_emission_shots || (cfg!(feature = "mutants") && self.mutant != 0)
    }

    /// Can any qubit ever leak outside collapse-mode crosstalk?
    fn has_leak(&self) -> bool {
        self.w1_em[3] > 0.0
            || self.w2_em[15..].iter().any(|&w| w > 0.0)
            || self.idle_lin_w[3] > 0.0
            || self.idle_sin_w[3] != 0.0
            || self.prep_leak_ratio > 0.0
    }

    pub fn general_idle(&self) -> bool {
        self.idle_lin_w != [0.0, 0.0, 1.0, 0.0] || self.idle_sin_w != [0.0, 0.0, 1.0, 0.0]
    }

    pub fn from_json(s: &str) -> Result<Self, String> {
        let v: serde_json::Value = serde_json::from_str(s).map_err(|e| e.to_string())?;
        let o = v.as_object().ok_or("model JSON must be an object")?;
        let mut m = QtmModel::default();
        // parameter maps (PECOS GeneralNoiseModelBuilder semantics)
        let (mut sc, mut s_p1, mut s_p2, mut s_meas, mut s_prep, mut s_em, mut s_idle, mut s_xt) = (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0);
        let mut l2d = false;
        for (k, val) in o {
            let f = || val.as_f64().ok_or(format!("{k} must be a number"));
            match k.as_str() {
                "scale" => sc = f()?,
                "p1_scale" => s_p1 = f()?,
                "p2_scale" => s_p2 = f()?,
                "meas_scale" => s_meas = f()?,
                "prep_scale" => s_prep = f()?,
                "emission_scale" => s_em = f()?,
                "idle_scale" => s_idle = f()?,
                "xtalk_scale" => s_xt = f()?,
                "average_p1" => {
                    if o.contains_key("p1") {
                        return Err("average_p1 and p1 both given".into());
                    }
                    m.p1 = 1.5 * f()?
                }
                "average_p2" => {
                    if o.contains_key("p2") {
                        return Err("average_p2 and p2 both given".into());
                    }
                    m.p2 = 1.25 * f()?
                }
                "seepage_prob" => {
                    let v = f()?;
                    if o.contains_key("p1_seepage_prob") || o.contains_key("p2_seepage_prob") {
                        return Err("seepage_prob with p1/p2_seepage_prob".into());
                    }
                    m.p1_seepage_prob = v;
                    m.p2_seepage_prob = v;
                }
                "noiseless_gate" => {
                    for g in val.as_array().ok_or("noiseless_gate must be a list")? {
                        let g = g.as_str().ok_or("noiseless_gate entries are strings")?.to_lowercase();
                        if !["h", "x", "y", "z", "rz", "r1xy", "cx", "szz", "rzz"].contains(&g.as_str()) {
                            return Err(format!("noiseless_gate: unknown gate '{g}'"));
                        }
                        m.noiseless.push(g);
                    }
                }
                "p1" => m.p1 = f()?,
                "p2" => m.p2 = f()?,
                "p1_emission_ratio" => m.p1_emission_ratio = f()?,
                "p2_emission_ratio" => m.p2_emission_ratio = f()?,
                "p_meas_0" => m.p_meas_0 = f()?,
                "p_meas_1" => m.p_meas_1 = f()?,
                "p_prep" => m.p_prep = f()?,
                "angle_a" => m.angle_a = f()?,
                "angle_b" => m.angle_b = f()?,
                "angle_c" => m.angle_c = f()?,
                "angle_d" => m.angle_d = f()?,
                "angle_power" => m.angle_power = f()?,
                "p1_seepage_prob" => m.p1_seepage_prob = f()?,
                "p2_seepage_prob" => m.p2_seepage_prob = f()?,
                "leakage_scale" => m.leakage_scale = f()?,
                "prep_leak_ratio" => m.prep_leak_ratio = f()?,
                "idle_round_p" => m.idle_round_p = f()?,
                "max_2q_per_round" => {
                    let r = f()?;
                    if !(r.is_finite() && r >= 1.0 && r.fract() == 0.0 && r < (u64::MAX as f64)) {
                        return Err("max_2q_per_round must be a positive integer".into());
                    }
                    m.max_2q_per_round = r as usize
                }
                "idle_after_2q_linear_p" => m.idle_after_2q_linear_p = f()?,
                "idle_after_2q_sin2_p" => m.idle_after_2q_sin2_p = f()?,
                "idle_after_2q_linear_axes" => m.idle_lin_w = parse_axes(k, val, true)?,
                "idle_after_2q_sin2_axes" => m.idle_sin_w = parse_axes(k, val, false)?,
                "meas_crosstalk_p" => m.meas_crosstalk_p = f()?,
                "meas_crosstalk_leak" => {
                    if f()? != 0.0 {
                        return Err("meas_crosstalk_leak > 0 not supported (documentation gives no split); use meas_crosstalk_model keys 0->L / 1->L".into());
                    }
                }
                "meas_crosstalk_model" => {
                    const KEYS: [&str; 6] = ["0->0", "0->1", "0->L", "1->1", "1->0", "1->L"];
                    let mut w = [[0.0f64; 3]; 2];
                    let mut seen = [false; 2];
                    for (pk, pv) in val.as_object().ok_or(format!("{k} must be an object"))? {
                        let i = KEYS
                            .iter()
                            .position(|x| x == pk)
                            .ok_or(format!("{k}: bad key '{pk}' (valid: 0->0, 0->1, 0->L, 1->1, 1->0, 1->L)"))?;
                        let x = pv.as_f64().ok_or(format!("{k}: weight must be a number"))?;
                        if x < 0.0 {
                            return Err(format!("{k}: negative weight"));
                        }
                        w[i / 3][i % 3] = x;
                        seen[i / 3] = true;
                    }
                    for g in 0..2 {
                        if seen[g] {
                            let t: f64 = w[g].iter().sum();
                            if (t - 1.0).abs() > 1e-5 {
                                return Err(format!("{k}: weights from state {g} must sum to 1, got {t}"));
                            }
                        } else {
                            w[g] = [1.0, 0.0, 0.0]; // missing group = identity (more lenient than PECOS)
                        }
                    }
                    m.xt_on = true;
                    m.xt_w = w;
                }
                "meas_crosstalk_batch" => match val.as_str() {
                    Some("each") => m.xt_run = false,
                    Some("run") => m.xt_run = true,
                    _ => return Err(format!("{k} must be \"each\" or \"run\"")),
                },
                "meas_crosstalk_prepared" => match val.as_str() {
                    Some("reset") => m.xt_all = false,
                    Some("all") => m.xt_all = true,
                    _ => return Err(format!("{k} must be \"reset\" or \"all\"")),
                },
                "_mutant" => {
                    if !cfg!(feature = "mutants") {
                        return Err("_mutant is only available in a build with cargo feature 'mutants'".into());
                    }
                    m.mutant = f()? as u8;
                }
                "leak2depolar" => l2d = val.as_bool().ok_or(format!("{k} must be a boolean"))?,
                "prep_crosstalk_p" => m.prep_crosstalk_p = f()?,
                "p1_pauli_model" | "p1_emission_model" => {
                    let em = k == "p1_emission_model";
                    let mut w = [0.0; 4];
                    for (pk, pv) in val.as_object().ok_or(format!("{k} must be an object"))? {
                        if pk.chars().count() != 1 {
                            return Err(format!("{k}: bad key {pk}"));
                        }
                        let i = leg_idx(pk.chars().next().unwrap())? as usize;
                        if i == 0 || (i == 4 && !em) {
                            return Err(format!("{k}: bad key {pk}"));
                        }
                        w[i - 1] = pv.as_f64().ok_or("weight must be a number")?;
                    }
                    let t: f64 = w.iter().sum();
                    if !t.is_finite() {
                        return Err(format!("{k}: weights sum is not finite"));
                    }
                    if t <= 0.0 {
                        return Err(format!("{k}: weights sum to 0"));
                    }
                    w.iter_mut().for_each(|x| *x /= t);
                    if em { m.w1_em = w } else { m.w1_pauli = [w[0], w[1], w[2]] }
                }
                "p2_pauli_model" | "p2_emission_model" => {
                    let em = k == "p2_emission_model";
                    let mut w = [0.0; 24];
                    for (pk, pv) in val.as_object().ok_or(format!("{k} must be an object"))? {
                        let c: Vec<char> = pk.chars().collect();
                        if c.len() != 2 {
                            return Err(format!("{k}: bad key {pk}"));
                        }
                        let (a, b) = (leg_idx(c[0])?, leg_idx(c[1])?);
                        let idx = if a < 4 && b < 4 {
                            let kk = a as usize * 4 + b as usize;
                            if kk == 0 {
                                return Err(format!("{k}: II not allowed"));
                            }
                            kk - 1
                        } else {
                            if !em {
                                return Err(format!("{k}: leakage key {pk} only allowed in p2_emission_model"));
                            }
                            15 + L2_KEYS.iter().position(|&t| t == (a, b)).unwrap()
                        };
                        w[idx] = pv.as_f64().ok_or("weight must be a number")?;
                    }
                    let t: f64 = w.iter().sum();
                    if !t.is_finite() {
                        return Err(format!("{k}: weights sum is not finite"));
                    }
                    if t <= 0.0 {
                        return Err(format!("{k}: weights sum to 0"));
                    }
                    w.iter_mut().for_each(|x| *x /= t);
                    if em { m.w2_em = w } else { m.w2_pauli.copy_from_slice(&w[..15]) }
                }
                "exact_leak_shots" => m.exact_leak_shots = val.as_bool().ok_or(format!("{k} must be a boolean"))?,
                "exact_emission_shots" => m.exact_emission_shots = val.as_bool().ok_or(format!("{k} must be a boolean"))?,
                "certificate" => m.certificate = val.as_bool().ok_or(format!("{k} must be a boolean"))?,
                "algebraic_reference" => m.algebraic_reference = val.as_bool().ok_or(format!("{k} must be a boolean"))?,
                "parity_route" => m.parity_route = val.as_bool().ok_or(format!("{k} must be a boolean"))?,
                other => return Err(format!("unknown or unsupported key '{other}'")),
            }
        }
        if l2d {
            if o.get("leakage_scale").and_then(|v| v.as_f64()).is_some_and(|v| v != 0.0) {
                return Err("leak2depolar (== leakage_scale 0) conflicts with leakage_scale != 0".into());
            }
            m.leakage_scale = 0.0;
        }
        for (k, v) in [
            ("scale", sc),
            ("p1_scale", s_p1),
            ("p2_scale", s_p2),
            ("meas_scale", s_meas),
            ("prep_scale", s_prep),
            ("emission_scale", s_em),
            ("idle_scale", s_idle),
            ("xtalk_scale", s_xt),
        ] {
            if !(v.is_finite() && v >= 0.0) {
                return Err(format!("{k} is {v}: a scale must be 0 or more"));
            }
        }
        m.check("")?;
        // scale rule (PECOS source general.rs; leakage_scale is NOT scaled)
        m.p1 *= s_p1 * sc;
        m.p2 *= s_p2 * sc;
        m.p_meas_0 *= s_meas * sc;
        m.p_meas_1 *= s_meas * sc;
        m.p_prep *= s_prep * sc;
        // a ratio is capped at 1 after scaling, as in PECOS
        m.prep_leak_ratio = (m.prep_leak_ratio * sc).min(1.0);
        m.p1_emission_ratio = (m.p1_emission_ratio * s_em * sc).min(1.0);
        m.p2_emission_ratio = (m.p2_emission_ratio * s_em * sc).min(1.0);
        m.idle_after_2q_linear_p *= sc * s_idle;
        m.idle_round_p *= sc * s_idle; // not a PECOS key; scaled like the other memory errors
        // sin^2 family: the input is a probability sin^2(theta); the source scales the RATE theta (source-read;
        // the PECOS 0.11 wheel does not scale it, so this is never compared against the wheel)
        m.idle_sin_theta = sc * s_idle * m.idle_after_2q_sin2_p.max(0.0).sqrt().min(1.0).asin();
        m.idle_after_2q_sin2_p = m.idle_sin_theta.sin().powi(2);
        m.meas_crosstalk_p *= s_xt * s_meas * sc;
        m.prep_crosstalk_p *= s_xt * s_prep * sc;
        m.check(" after scaling")?;
        Ok(m)
    }

    /// Every probability is in [0, 1], every weight is 0 or more, and the angle rule stays in [0, 1].
    fn check(&self, when: &str) -> Result<(), String> {
        for (k, v) in [
            ("p1", self.p1),
            ("p2", self.p2),
            ("p1_emission_ratio", self.p1_emission_ratio),
            ("p2_emission_ratio", self.p2_emission_ratio),
            ("p1_seepage_prob", self.p1_seepage_prob),
            ("p2_seepage_prob", self.p2_seepage_prob),
            ("leakage_scale", self.leakage_scale),
            ("prep_leak_ratio", self.prep_leak_ratio),
            ("p_prep", self.p_prep),
            ("p_meas_0", self.p_meas_0),
            ("p_meas_1", self.p_meas_1),
            ("idle_round_p", self.idle_round_p),
            ("idle_after_2q_linear_p", self.idle_after_2q_linear_p),
            ("idle_after_2q_sin2_p", self.idle_after_2q_sin2_p),
            ("meas_crosstalk_p", self.meas_crosstalk_p),
            ("prep_crosstalk_p", self.prep_crosstalk_p),
        ] {
            if !(0.0..=1.0).contains(&v) {
                return Err(format!("{k} is {v}{when}: it must be between 0 and 1"));
            }
        }
        let weights = [
            ("p1_pauli_model", &self.w1_pauli[..]),
            ("p1_emission_model", &self.w1_em[..]),
            ("p2_pauli_model", &self.w2_pauli[..]),
            ("p2_emission_model", &self.w2_em[..]),
        ];
        for (k, w) in weights {
            if w.iter().any(|x| !(x.is_finite() && *x >= 0.0)) {
                return Err(format!("{k}: a weight is negative or not a number"));
            }
        }
        if self.idle_sin_theta > 0.0 && self.idle_sin_w.iter().any(|&w| !(w * self.idle_sin_theta).is_finite()) {
            return Err(format!("idle_after_2q_sin2_axes: weight * theta is not finite{when}"));
        }
        if !(self.angle_power.is_finite() && self.angle_power >= 0.0) {
            return Err(format!("angle_power is {}: it must be 0 or more", self.angle_power));
        }
        // the rule is monotonic in |angle|, so its ends are enough
        for (a, b) in [(self.angle_a, self.angle_b), (self.angle_c, self.angle_d)] {
            for f in [b, a + b] {
                if !(0.0..=1.0).contains(&(self.p2 * f)) {
                    return Err(format!(
                        "angle_a, angle_b, angle_c, angle_d: with p2 = {} they give an error chance of {}{when}: it must be between 0 and 1",
                        self.p2,
                        self.p2 * f
                    ));
                }
            }
        }
        Ok(())
    }

    /// PECOS p2_angle_error_rate with the signed principal angle in (-pi, pi].
    pub fn p2_for_angle(&self, theta: f64) -> f64 {
        let mut t = theta.rem_euclid(2.0 * PI);
        if t > PI {
            t -= 2.0 * PI;
        }
        let x = (t / PI).abs();
        let f = if t < 0.0 {
            self.angle_a * x.powf(self.angle_power) + self.angle_b
        } else if t > 0.0 {
            self.angle_c * x.powf(self.angle_power) + self.angle_d
        } else {
            (self.angle_b + self.angle_d) / 2.0
        };
        (self.p2 * f).clamp(0.0, 1.0)
    }
}

trait Tab {
    fn app(&mut self, p: Prim);
    fn meas(&mut self, q: usize, rnd: bool) -> bool;
}
impl Tab for Tableau {
    fn app(&mut self, p: Prim) {
        self.apply(p)
    }
    fn meas(&mut self, q: usize, rnd: bool) -> bool {
        self.measure_with(q, rnd).0
    }
}
impl Tab for PTab {
    fn app(&mut self, p: Prim) {
        self.apply(p)
    }
    fn meas(&mut self, q: usize, rnd: bool) -> bool {
        self.measure_with(q, rnd)
    }
}

/// Column-major packed stabilizer tableau for n <= 63: x[j], z[j] are u128 bitmasks over the 2n+1 rows
/// (rows 0..n destabilizers, n..2n stabilizers, 2n scratch). Gates are O(1) word ops (Aaronson-Gottesman rules).
struct PTab {
    n: usize,
    x: Vec<u128>,
    z: Vec<u128>,
    r: u128,
}

impl PTab {
    fn new(n: usize) -> Self {
        let mut t = PTab { n, x: vec![0; n], z: vec![0; n], r: 0 };
        for i in 0..n {
            t.x[i] |= 1u128 << i;
            t.z[i] |= 1u128 << (n + i);
        }
        t
    }
    #[inline]
    fn apply(&mut self, p: Prim) {
        match p {
            Prim::H(a) => {
                self.r ^= self.x[a] & self.z[a];
                std::mem::swap(&mut self.x[a], &mut self.z[a]);
            }
            Prim::S(a) => {
                self.r ^= self.x[a] & self.z[a];
                self.z[a] ^= self.x[a];
            }
            Prim::Cx(a, b) => {
                let (xa, za, xb, zb) = (self.x[a], self.z[a], self.x[b], self.z[b]);
                self.r ^= xa & zb & !(xb ^ za);
                self.x[b] = xb ^ xa;
                self.z[a] = za ^ zb;
            }
        }
    }
    #[inline]
    fn bit(v: u128, i: usize) -> i32 {
        ((v >> i) & 1) as i32
    }
    /// row h <- row h * row i (with phase)
    fn rowsum(&mut self, h: usize, i: usize) {
        let mut e: i32 = 2 * Self::bit(self.r, h) + 2 * Self::bit(self.r, i);
        for j in 0..self.n {
            let (x1, z1, x2, z2) = (Self::bit(self.x[j], i), Self::bit(self.z[j], i), Self::bit(self.x[j], h), Self::bit(self.z[j], h));
            e += match (x1, z1) {
                (0, 0) => 0,
                (1, 1) => z2 - x2,
                (1, 0) => z2 * (2 * x2 - 1),
                _ => x2 * (1 - 2 * z2),
            };
            let hm = 1u128 << h;
            if x1 == 1 {
                self.x[j] ^= hm;
            }
            if z1 == 1 {
                self.z[j] ^= hm;
            }
        }
        let hm = 1u128 << h;
        if e.rem_euclid(4) == 2 { self.r |= hm } else { self.r &= !hm }
    }
    fn measure_with(&mut self, a: usize, rnd: bool) -> bool {
        let n = self.n;
        let stab_mask: u128 = ((1u128 << n) - 1) << n;
        let xa = self.x[a];
        if xa & stab_mask != 0 {
            let p = (xa & stab_mask).trailing_zeros() as usize;
            let mut rows = xa & !(1u128 << p) & ((1u128 << (2 * n)) - 1);
            while rows != 0 {
                let i = rows.trailing_zeros() as usize;
                rows &= rows - 1;
                self.rowsum(i, p);
            }
            // row p-n <- row p ; row p <- +/- Z_a
            let (pm, dm) = (1u128 << p, 1u128 << (p - n));
            for j in 0..n {
                let xb = self.x[j] & pm != 0;
                let zb = self.z[j] & pm != 0;
                if xb {
                    self.x[j] |= dm
                } else {
                    self.x[j] &= !dm
                }
                if zb {
                    self.z[j] |= dm
                } else {
                    self.z[j] &= !dm
                }
                self.x[j] &= !pm;
                if j == a { self.z[j] |= pm } else { self.z[j] &= !pm }
            }
            if self.r & pm != 0 {
                self.r |= dm
            } else {
                self.r &= !dm
            }
            if rnd {
                self.r |= pm
            } else {
                self.r &= !pm
            }
            rnd
        } else {
            let s = 2 * n;
            let sm = 1u128 << s;
            for j in 0..n {
                self.x[j] &= !sm;
                self.z[j] &= !sm;
            }
            self.r &= !sm;
            let mut rows = xa & ((1u128 << n) - 1);
            while rows != 0 {
                let i = rows.trailing_zeros() as usize;
                rows &= rows - 1;
                self.rowsum(s, i + n);
            }
            self.r & sm != 0
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct Ev {
    shot: u32,
    emission: bool,
    pa: u8,
    pb: u8,
}

fn pauli_prims(q: usize, k: u8, v: &mut Vec<Prim>) {
    // X = H S S H, Z = S S, Y = Z then X (global phases irrelevant)
    let z = [Prim::S(q), Prim::S(q)];
    let x = [Prim::H(q), Prim::S(q), Prim::S(q), Prim::H(q)];
    match k {
        1 => v.extend(x),
        2 => {
            v.extend(z);
            v.extend(x)
        }
        3 => v.extend(z),
        _ => {}
    }
}

pub struct QtmPlan {
    circ: Arc<Circuit>,
    m: Arc<QtmModel>,
    lowered: Vec<Vec<Prim>>,
    refbits: Vec<bool>,
    loc_p: Vec<f64>,
    /// per op: gate type is in noiseless_gate (PECOS then also skips idle_after_2q on it)
    quiet: Vec<bool>,
    /// per op: (qubit, Z probability) idle-dephasing insertions applied BEFORE the op
    idle_before: Vec<Vec<(usize, f64)>>,
    /// per reset op: previously prepared qubits (prep-crosstalk victims)
    prep_victims: Vec<Vec<usize>>,
    /// per measure op (collapse mode): previously reset qubits other than the measured one
    meas_victims: Vec<Vec<usize>>,
    /// the same as (op, victim) pairs
    prep_pairs: Vec<(u32, u32)>,
    meas_pairs: Vec<(u32, u32)>,
    /// qubit has no reset and no non-empty 2Q gate operand anywhere in the circuit (see new())
    isolated: Vec<bool>,
    /// idle leaks on isolated qubits stay in the frame path (see new(), sample_events(), block())
    leak_frame: bool,
    /// per op: Some((pa, pb)) when the op's lowered gate equals a Pauli up to global phase (codes 0 I, 1 X, 2 Y, 3 Z
    /// per operand; pb = 0 for 1Q). Removing such a gate is that Pauli on the frame, so its emission needs no tableau.
    em_pauli: Vec<Option<(u8, u8)>>,
    /// emissions on em_pauli gates stay in the frame path (see new(), sample_events(), block())
    em_frame: bool,
    /// per op: short frame program (route.rs)
    simple: Vec<Vec<route::FG>>,
}

/// If `prims` (touching only qubits a and b; b == usize::MAX for a 1Q op) equal a Pauli up to global phase, return
/// its code on each operand (0 I, 1 X, 2 Y, 3 Z). Method: Heisenberg images on a local 1-2 qubit tableau; U is a
/// Pauli iff U X_i U^dag = +/- X_i and U Z_i U^dag = +/- Z_i for every i. X_i -> -X_i means a Z part on i,
/// Z_i -> -Z_i means an X part on i.
fn prims_as_pauli(prims: &[Prim], a: usize, b: usize) -> Option<(u8, u8)> {
    let nq = if b == usize::MAX { 1 } else { 2 };
    let loc = |q: usize| {
        if q == a {
            Some(0)
        } else if b != usize::MAX && q == b {
            Some(1)
        } else {
            None
        }
    };
    let mut t = PTab::new(nq);
    for &p in prims {
        t.apply(match p {
            Prim::H(q) => Prim::H(loc(q)?),
            Prim::S(q) => Prim::S(loc(q)?),
            Prim::Cx(q, r) => Prim::Cx(loc(q)?, loc(r)?),
        });
    }
    let mut code = [0u8; 2];
    for i in 0..nq {
        for j in 0..nq {
            let want = (j == i) as u128;
            // column j: bit i = destabiliser row i (image of X_i), bit nq+i = stabiliser row (image of Z_i)
            if (t.x[j] >> i) & 1 != want || (t.z[j] >> i) & 1 != 0 || (t.x[j] >> (nq + i)) & 1 != 0 || (t.z[j] >> (nq + i)) & 1 != want {
                return None;
            }
        }
        let zpart = (t.r >> i) & 1 == 1;
        let xpart = (t.r >> (nq + i)) & 1 == 1;
        code[i] = match (xpart, zpart) {
            (false, false) => 0,
            (true, false) => 1,
            (true, true) => 2,
            (false, true) => 3,
        };
    }
    Some((code[0], code[1]))
}

fn loc_p_is_quiet(op: &Op, nl: &[String]) -> bool {
    let name = match *op {
        Op::G1(g, _) => match g {
            G1::H => "h",
            G1::X => "x",
            G1::Y => "y",
            G1::Z => "z",
            G1::S | G1::Sdg | G1::Rz(_) => "rz",
            G1::Rx(_) | G1::Ry(_) => "r1xy",
        },
        Op::Cx(..) => "cx",
        Op::Zz(..) => "szz",
        Op::Rzz(..) => "rzz",
        _ => return false,
    };
    nl.iter().any(|g| g == name)
}

/// Idle schedule: 2Q layers (1 + max(last operand layer, barrier floor)), rounds of <= r_max gates,
/// idle rounds n(q,L) = r_L - [q gated in L], applied before q's first op belonging to a layer >= L.
/// Returns per op the list of (qubit, idle-round count).
fn idle_schedule(circ: &Circuit, r_max: usize) -> Vec<Vec<(usize, u32)>> {
    let n = circ.n_qubits;
    let two = |op: &Op| match *op {
        Op::Cx(a, b) | Op::Zz(a, b) | Op::Rzz(_, a, b) => Some((a, b)),
        _ => None,
    };
    // pass 1: layer of each 2Q op
    let mut last = vec![0usize; n];
    let mut floor = 0usize;
    let mut op_layer2 = vec![0usize; circ.ops.len()];
    let mut max_l = 0usize;
    for (oi, op) in circ.ops.iter().enumerate() {
        if let Some((a, b)) = two(op) {
            let l = 1 + last[a].max(last[b]).max(floor);
            last[a] = l;
            last[b] = l;
            op_layer2[oi] = l;
            max_l = max_l.max(l);
        } else if matches!(op, Op::Barrier) {
            floor = floor.max(last.iter().copied().max().unwrap_or(0));
        }
    }
    let nl = max_l + 2; // layers 1..=max_l, virtual final layer max_l+1
    let mut g = vec![0usize; nl];
    let mut gated = vec![vec![false; n]; nl];
    for (oi, op) in circ.ops.iter().enumerate() {
        if let Some((a, b)) = two(op) {
            let l = op_layer2[oi];
            g[l] += 1;
            gated[l][a] = true;
            gated[l][b] = true;
        }
    }
    let r: Vec<usize> = g.iter().map(|&x| x.div_ceil(r_max)).collect();
    // barrier caps: cap at a barrier = highest 2Q layer among gates before it
    let mut run_max = 0usize;
    let mut bcap = vec![0usize; circ.ops.len()];
    for (oi, op) in circ.ops.iter().enumerate() {
        if two(op).is_some() {
            run_max = run_max.max(op_layer2[oi]);
        } else if matches!(op, Op::Barrier) {
            bcap[oi] = run_max;
        }
    }
    // pass 2 (backward): layer each op belongs to, per qubit: min(next 2Q layer of q, cap of the next barrier)
    let mut next2 = vec![max_l + 1; n];
    let mut next_cap = max_l + 1;
    let mut op_layer: Vec<Vec<(usize, usize)>> = vec![vec![]; circ.ops.len()]; // (qubit, layer)
    for (oi, op) in circ.ops.iter().enumerate().rev() {
        if let Some((a, b)) = two(op) {
            let l = op_layer2[oi];
            next2[a] = l;
            next2[b] = l;
            op_layer[oi] = vec![(a, l), (b, l)];
        } else {
            match *op {
                Op::G1(_, q) | Op::Measure(q, _) | Op::Reset(q) => op_layer[oi] = vec![(q, next2[q].min(next_cap))],
                Op::Barrier => next_cap = bcap[oi],
                _ => {}
            }
        }
    }
    // pass 3 (forward): accumulate idle rounds
    let mut applied = vec![0usize; n];
    let mut out = vec![vec![]; circ.ops.len()];
    for oi in 0..circ.ops.len() {
        for &(q, lop) in &op_layer[oi] {
            let mut cnt = 0u32;
            for l in (applied[q] + 1)..=lop {
                if l <= max_l {
                    cnt += (r[l] - gated[l][q] as usize) as u32;
                }
            }
            if lop > applied[q] {
                applied[q] = lop;
            }
            if cnt > 0 {
                out[oi].push((q, cnt));
            }
        }
    }
    out
}

impl QtmPlan {
    pub fn new(circ: &Circuit, m: &QtmModel) -> Result<Self, String> {
        if circ.n_qubits == 0 {
            return Err("empty circuit".into());
        }
        let mut lowered = vec![];
        let mut loc_p = vec![];
        let mut quiet = vec![];
        for op in &circ.ops {
            lowered.push(lower(op)?);
            let nl = |name: &str| m.noiseless.iter().any(|g| g == name);
            quiet.push(match *op {
                Op::G1(..) | Op::Cx(..) | Op::Zz(..) | Op::Rzz(..) => loc_p_is_quiet(op, &m.noiseless),
                _ => false,
            });
            loc_p.push(match *op {
                Op::G1(g, _) => {
                    let name = match g {
                        G1::H => "h",
                        G1::X => "x",
                        G1::Y => "y",
                        G1::Z => "z",
                        // PECOS lowers S, Sdg to RZ and RX/RY to R1XY; noiseless names follow
                        G1::S | G1::Sdg | G1::Rz(_) => "rz",
                        G1::Rx(_) | G1::Ry(_) => "r1xy",
                    };
                    if nl(name) { 0.0 } else { m.p1 }
                }
                Op::Cx(..) => {
                    if nl("cx") {
                        0.0
                    } else {
                        m.p2
                    }
                }
                // native ZZ = PECOS "szz": NOT angle-scaled; only rzz scales
                Op::Zz(..) => {
                    if nl("szz") {
                        0.0
                    } else {
                        m.p2
                    }
                }
                Op::Rzz(t, ..) => {
                    if nl("rzz") {
                        0.0
                    } else {
                        m.p2_for_angle(t)
                    }
                }
                // prep-leak mode only: prep faults become pre-sampled events (a leak sends the shot exact)
                Op::Reset(..) if m.prep_leak_ratio > 0.0 => m.p_prep,
                _ => 0.0,
            });
        }
        let refbits = reference_sample(circ)?;
        let mut idle_before = vec![vec![]; circ.ops.len()];
        if m.idle_round_p > 0.0 {
            let one_m = 1.0 - 2.0 * m.idle_round_p;
            for (oi, v) in idle_schedule(circ, m.max_2q_per_round).into_iter().enumerate() {
                idle_before[oi] = v.into_iter().map(|(q, k)| (q, (1.0 - one_m.powi(k as i32)) / 2.0)).collect();
            }
        }
        let mut left = MAX_VICTIMS;
        let mut room = |n: usize| {
            left = left.checked_sub(n).ok_or(format!("crosstalk: too many (operation, victim) pairs, the limit is {MAX_VICTIMS}"))?;
            Ok::<_, String>(())
        };
        let mut prep_victims = vec![vec![]; circ.ops.len()];
        if m.prep_crosstalk_p > 0.0 {
            let mut prepared: Vec<usize> = vec![];
            for (oi, op) in circ.ops.iter().enumerate() {
                if let Op::Reset(q) = *op {
                    if !prepared.contains(&q) {
                        prepared.push(q);
                    }
                    room(prepared.len())?;
                    prep_victims[oi] = prepared.iter().copied().filter(|&v| v != q).collect();
                }
            }
        }
        let mut meas_victims = vec![vec![]; circ.ops.len()];
        if m.xt_on && m.meas_crosstalk_p > 0.0 {
            let mut prepared: Vec<usize> = if m.xt_all { (0..circ.n_qubits).collect() } else { vec![] };
            if !m.xt_all && circ.n_qubits >= 2 && !circ.ops.iter().any(|o| matches!(o, Op::Reset(_))) {
                return Err("meas_crosstalk_model: the circuit has no reset, so no qubit is ever a crosstalk victim (PECOS 'prepared' rule); add resets or set meas_crosstalk_prepared \"all\"".into());
            }
            for (oi, op) in circ.ops.iter().enumerate() {
                match *op {
                    Op::Reset(q) => {
                        if !prepared.contains(&q) {
                            prepared.push(q);
                        }
                    }
                    Op::Measure(q, _) => {
                        if m.xt_run && oi > 0 && matches!(circ.ops[oi - 1], Op::Measure(..)) {
                            continue; // not the first of a run: no trigger of its own
                        }
                        room(prepared.len())?;
                        if m.xt_run {
                            let mut batch = vec![];
                            let mut j = oi;
                            while j < circ.ops.len() {
                                if let Op::Measure(qq, _) = circ.ops[j] {
                                    batch.push(qq);
                                    j += 1;
                                } else {
                                    break;
                                }
                            }
                            meas_victims[oi] = prepared.iter().copied().filter(|v| !batch.contains(v)).collect();
                        } else {
                            meas_victims[oi] = prepared.iter().copied().filter(|&v| v != q).collect();
                        }
                    }
                    _ => {}
                }
            }
        }
        let pairs = |v: &[Vec<usize>]| -> Vec<(u32, u32)> {
            v.iter().enumerate().flat_map(|(o, l)| l.iter().map(move |&q| (o as u32, q as u32))).collect()
        };
        let (prep_pairs, meas_pairs) = (pairs(&prep_victims), pairs(&meas_victims));
        let mut isolated = vec![true; circ.n_qubits];
        for (oi, op) in circ.ops.iter().enumerate() {
            match *op {
                Op::Reset(q) => isolated[q] = false,
                Op::Cx(a, b) | Op::Zz(a, b) | Op::Rzz(_, a, b) if !lowered[oi].is_empty() => {
                    isolated[a] = false;
                    isolated[b] = false;
                }
                _ => {}
            }
        }
        let leak_frame = !m.exact_leak_shots && m.leakage_scale >= 1.0 && !(cfg!(feature = "mutants") && m.mutant != 0);
        let em_pauli: Vec<Option<(u8, u8)>> = circ
            .ops
            .iter()
            .enumerate()
            .map(|(oi, op)| match *op {
                Op::G1(..) | Op::Cx(..) | Op::Zz(..) | Op::Rzz(..) => {
                    let (a, b) = Self::op_qubits(op);
                    prims_as_pauli(&lowered[oi], a, b)
                }
                _ => None,
            })
            .collect();
        // With leak_frame an operand can be leaked in the frame path; the exact path then makes a seep draw on an
        // emission, which the frame path does not model, so a non-zero seepage keeps emissions exact.
        let mutant = cfg!(feature = "mutants") && m.mutant != 0;
        let em_frame = !m.exact_emission_shots && !mutant && (!leak_frame || (m.p1_seepage_prob == 0.0 && m.p2_seepage_prob == 0.0));
        let simple = circ.ops.iter().zip(&lowered).map(|(op, l)| route::simplify(op, l)).collect();
        Ok(QtmPlan {
            circ: Arc::new(circ.clone()),
            m: Arc::new(m.clone()),
            simple,
            lowered,
            refbits,
            loc_p,
            quiet,
            idle_before,
            prep_victims,
            meas_victims,
            prep_pairs,
            meas_pairs,
            isolated,
            leak_frame,
            em_pauli,
            em_frame,
        })
    }

    fn sample_events(&self, shots: usize, rng: &mut Rng) -> (Vec<Vec<Ev>>, Vec<bool>, Vec<Vec<(u32, u32, u8)>>) {
        let words = shots.div_ceil(64);
        let mut mask = vec![0u64; words];
        let mut evs: Vec<Vec<Ev>> = vec![vec![]; self.circ.ops.len()];
        let mut exact = vec![false; shots];
        for (oi, op) in self.circ.ops.iter().enumerate() {
            let p = self.loc_p[oi];
            if p <= 0.0 {
                continue;
            }
            bern_mask(p, &mut mask, rng);
            let two = matches!(op, Op::Cx(..) | Op::Zz(..) | Op::Rzz(..));
            let reset = matches!(op, Op::Reset(..));
            for (wi, &w0) in mask.iter().enumerate() {
                let mut w = w0;
                while w != 0 {
                    let s = wi * 64 + w.trailing_zeros() as usize;
                    w &= w - 1;
                    if s >= shots {
                        continue;
                    }
                    if reset {
                        // prep fault: leak with prep_leak_ratio (pa = 4) else X (pa = 1)
                        let leak = rng::occurs(rng, self.m.prep_leak_ratio);
                        if leak {
                            exact[s] = true;
                        }
                        evs[oi].push(Ev { shot: s as u32, emission: leak, pa: if leak { 4 } else { 1 }, pb: 0 });
                        continue;
                    }
                    let (er, wp, we): (f64, &[f64], &[f64]) = if two {
                        (self.m.p2_emission_ratio, &self.m.w2_pauli, &self.m.w2_em)
                    } else {
                        (self.m.p1_emission_ratio, &self.m.w1_pauli, &self.m.w1_em)
                    };
                    let emission = rng::occurs(rng, er);
                    let idx = rng::pick(rng, if emission { we } else { wp });
                    let (pa, pb) = if !two {
                        ((idx + 1) as u8, 0)
                    } else if idx < 15 {
                        let k = idx + 1;
                        ((k / 4) as u8, (k % 4) as u8)
                    } else {
                        L2_KEYS[idx - 15]
                    };
                    // an emission whose removed gate is a Pauli and which has no leak leg stays in the frame path
                    if emission && !(self.em_frame && pa != 4 && pb != 4 && self.em_pauli[oi].is_some()) {
                        exact[s] = true;
                    }
                    evs[oi].push(Ev { shot: s as u32, emission, pa, pb });
                }
            }
        }
        // general idle events after 2Q gates, sampled after all gate faults (the default model draws nothing here)
        let mut iev: Vec<Vec<(u32, u32, u8)>> = vec![vec![]; self.circ.ops.len()];
        if self.m.general_idle() {
            let m = &*self.m;
            let theta = m.idle_sin_theta;
            for (oi, op) in self.circ.ops.iter().enumerate() {
                let (a, b) = Self::op_qubits(op);
                if b == usize::MAX || self.quiet[oi] {
                    continue;
                }
                for q in [a, b] {
                    if m.idle_after_2q_linear_p > 0.0 {
                        bern_mask(m.idle_after_2q_linear_p, &mut mask, rng);
                        for (wi, &w0) in mask.iter().enumerate() {
                            let mut w = w0;
                            while w != 0 {
                                let s = wi * 64 + w.trailing_zeros() as usize;
                                w &= w - 1;
                                if s >= shots {
                                    continue;
                                }
                                let c = (rng::pick(rng, &m.idle_lin_w) + 1) as u8;
                                if c == 4 && !(self.leak_frame && self.isolated[q]) {
                                    exact[s] = true;
                                }
                                iev[oi].push((s as u32, q as u32, c));
                            }
                        }
                    }
                    if m.idle_after_2q_sin2_p > 0.0 {
                        for ax in 0..4 {
                            let pa = (m.idle_sin_w[ax] * theta).sin().powi(2);
                            if pa <= 0.0 {
                                continue;
                            }
                            bern_mask(pa, &mut mask, rng);
                            for (wi, &w0) in mask.iter().enumerate() {
                                let mut w = w0;
                                while w != 0 {
                                    let s = wi * 64 + w.trailing_zeros() as usize;
                                    w &= w - 1;
                                    if s >= shots {
                                        continue;
                                    }
                                    if ax == 3 && !(self.leak_frame && self.isolated[q]) {
                                        exact[s] = true;
                                    }
                                    iev[oi].push((s as u32, q as u32, (ax + 1) as u8));
                                }
                            }
                        }
                    }
                }
            }
        }
        // collapse-mode meas crosstalk events (marker code 9), sampled last
        if self.m.xt_on && self.m.meas_crosstalk_p > 0.0 {
            for oi in 0..self.circ.ops.len() {
                for &v in &self.meas_victims[oi] {
                    bern_mask(self.m.meas_crosstalk_p, &mut mask, rng);
                    for (wi, &w0) in mask.iter().enumerate() {
                        let mut w = w0;
                        while w != 0 {
                            let sidx = wi * 64 + w.trailing_zeros() as usize;
                            w &= w - 1;
                            if sidx >= shots {
                                continue;
                            }
                            exact[sidx] = true;
                            iev[oi].push((sidx as u32, v as u32, 9));
                        }
                    }
                }
            }
        }
        (evs, exact, iev)
    }

    fn op_qubits(op: &Op) -> (usize, usize) {
        match *op {
            Op::G1(_, q) => (q, usize::MAX),
            Op::Cx(a, b) | Op::Zz(a, b) | Op::Rzz(_, a, b) => (a, b),
            _ => (usize::MAX, usize::MAX),
        }
    }

    /// Returns record bits [shot][cbit] for `shots` shots (<= any size; one RNG stream).
    fn block(&self, shots: usize, rng: &mut Rng) -> Vec<u8> {
        let n = self.circ.n_qubits;
        let nc = self.circ.n_cbits;
        let m = &*self.m;
        let (evs, exact, iev) = self.sample_events(shots, rng);
        let words = shots.div_ceil(64);
        // ---- frame path (all shots; exact shots are overwritten below) ----
        let mut fr = Frame { w: words, x: vec![vec![0; words]; n], z: vec![vec![0; words]; n] };
        for q in 0..n {
            bern_mask(0.5, &mut fr.z[q], rng);
        }
        let mut rec = vec![vec![0u64; words]; nc];
        let mut mask = vec![0u64; words];
        let mut mask2 = vec![0u64; words];
        // lk[q] bit s = shot s has leaked qubit q. Only isolated qubits can get a bit (sample_events keeps every other
        // idle leak exact), and nothing clears it because isolated qubits are never reset. A leaked isolated qubit cannot
        // reach any other qubit, so its readouts are forced to 1 (then the p_meas_1 flip) and its faults are dropped,
        // which is what the exact path does. Faults and idle draws are not changed, so the RNG order is unchanged.
        let lf = self.leak_frame;
        let mut lk = vec![vec![0u64; words]; n];
        let bit = |v: &Vec<u64>, s: usize| (v[s >> 6] >> (s & 63)) & 1 == 1;
        let mut mi = 0usize;
        let zflip = |fr: &mut Frame, q: usize, p: f64, mask: &mut Vec<u64>, rng: &mut Rng| {
            bern_mask(p, mask, rng);
            for i in 0..words {
                fr.z[q][i] ^= mask[i];
            }
        };
        for (oi, op) in self.circ.ops.iter().enumerate() {
            for &(q, p) in &self.idle_before[oi] {
                zflip(&mut fr, q, p, &mut mask, rng);
            }
            let mut_idle_before = cfg!(feature = "mutants") && m.mutant == 4;
            if mut_idle_before {
                // M4: after-2Q idle noise applied BEFORE the gate (frame path)
                let (a0, b0) = Self::op_qubits(op);
                if b0 != usize::MAX && !self.quiet[oi] {
                    if m.general_idle() {
                        for &(s, q, c) in &iev[oi] {
                            if !exact[s as usize] {
                                fr.pauli(q as usize, c as usize, s as usize);
                            }
                        }
                    } else {
                        for q in [a0, b0] {
                            if m.idle_after_2q_linear_p > 0.0 {
                                zflip(&mut fr, q, m.idle_after_2q_linear_p, &mut mask, rng);
                            }
                            if m.idle_after_2q_sin2_p > 0.0 {
                                zflip(&mut fr, q, m.idle_after_2q_sin2_p, &mut mask, rng);
                            }
                        }
                    }
                }
            }
            for &p in &self.lowered[oi] {
                fr.prim(p);
            }
            let (a, b) = Self::op_qubits(op);
            let is_reset = matches!(op, Op::Reset(..));
            for e in &evs[oi] {
                let s = e.shot as usize;
                if exact[s] || is_reset {
                    continue;
                }
                if lf && (bit(&lk[a], s) || (b != usize::MAX && bit(&lk[b], s))) {
                    continue; // a leaked operand: neither operand gets its Pauli (exact path: `Some(_) if lk`)
                }
                if e.emission {
                    // frame-path emission (sample_events: em_frame, em_pauli Some, no leak leg). The reference applied
                    // the gate = Pauli R for every shot; this shot skips it, so the frame gets R again, then the Paulis.
                    let (ra, rb) = self.em_pauli[oi].expect("frame-path emission on a non-Pauli gate");
                    fr.pauli(a, ra as usize, s);
                    if b != usize::MAX {
                        fr.pauli(b, rb as usize, s);
                    }
                }
                fr.pauli(a, e.pa as usize, s);
                if b != usize::MAX {
                    fr.pauli(b, e.pb as usize, s);
                }
            }
            if mut_idle_before {
            } else if b != usize::MAX && !self.quiet[oi] && m.general_idle() {
                for &(s, q, c) in &iev[oi] {
                    let (s, q) = (s as usize, q as usize);
                    if !exact[s] {
                        if lf && c == 4 {
                            lk[q][s >> 6] |= 1u64 << (s & 63); // idle leak on an isolated qubit (never a Pauli)
                        } else if lf && bit(&lk[q], s) {
                            // already leaked: idle events on a leaked qubit are skipped (exact path: `if leaked[q]`)
                        } else {
                            fr.pauli(q, c as usize, s);
                        }
                    }
                }
            } else if b != usize::MAX && !self.quiet[oi] {
                for q in [a, b] {
                    if m.idle_after_2q_linear_p > 0.0 {
                        zflip(&mut fr, q, m.idle_after_2q_linear_p, &mut mask, rng);
                    }
                    if m.idle_after_2q_sin2_p > 0.0 {
                        zflip(&mut fr, q, m.idle_after_2q_sin2_p, &mut mask, rng);
                    }
                }
            }
            match *op {
                Op::Measure(q, c) => {
                    if m.meas_crosstalk_p > 0.0 && !m.xt_on {
                        for v in (0..n).filter(|&v| v != q) {
                            zflip(&mut fr, v, m.meas_crosstalk_p * 0.5, &mut mask, rng);
                        }
                    }
                    let rb = if self.refbits[mi] { !0u64 } else { 0 };
                    mi += 1;
                    bern_mask(m.p_meas_0, &mut mask, rng);
                    bern_mask(m.p_meas_1, &mut mask2, rng);
                    for i in 0..words {
                        let t = (fr.x[q][i] ^ rb) | lk[q][i];
                        let flip = (mask[i] & !t) | (mask2[i] & t);
                        rec[c][i] = t ^ flip;
                    }
                    bern_mask(0.5, &mut fr.z[q], rng);
                }
                Op::Reset(q) => {
                    debug_assert!(lk[q].iter().all(|&w| w == 0), "leaked isolated qubit reset");
                    fr.x[q].iter_mut().for_each(|w| *w = 0);
                    bern_mask(0.5, &mut fr.z[q], rng);
                    if m.prep_leak_ratio > 0.0 {
                        // pre-sampled prep faults; non-exact shots only carry X faults
                        for e in &evs[oi] {
                            let s = e.shot as usize;
                            if !exact[s] {
                                fr.x[q][s >> 6] ^= 1u64 << (s & 63);
                            }
                        }
                    } else {
                        bern_mask(m.p_prep, &mut mask, rng);
                        for i in 0..words {
                            fr.x[q][i] ^= mask[i];
                        }
                    }
                    for &v in &self.prep_victims[oi] {
                        zflip(&mut fr, v, m.prep_crosstalk_p * 0.5, &mut mask, rng);
                    }
                }
                _ => {}
            }
        }
        let mut out = vec![0u8; shots * nc];
        for s in 0..shots {
            for c in 0..nc {
                out[s * nc + c] = ((rec[c][s >> 6] >> (s & 63)) & 1) as u8;
            }
        }
        // ---- exact path: per-shot tableau for shots with an emission (removed gate) ----
        let mut per_shot: Vec<(usize, usize, Ev)> = vec![]; // (shot, op index, event)
        for (oi, list) in evs.iter().enumerate() {
            for e in list {
                if exact[e.shot as usize] {
                    per_shot.push((e.shot as usize, oi, *e));
                }
            }
        }
        per_shot.sort_by_key(|t| (t.0, t.1));
        let mut idle_by_shot: std::collections::BTreeMap<usize, Vec<(usize, usize, u8)>> = Default::default();
        for (oi, list) in iev.iter().enumerate() {
            for &(s, q, c) in list {
                if exact[s as usize] {
                    idle_by_shot.entry(s as usize).or_default().push((oi, q as usize, c));
                }
            }
        }
        let mut i = 0;
        let mut done: std::collections::BTreeSet<usize> = Default::default();
        let none: Vec<(usize, usize, u8)> = vec![];
        while i < per_shot.len() {
            let s = per_shot[i].0;
            let mut j = i;
            while j < per_shot.len() && per_shot[j].0 == s {
                j += 1;
            }
            let row = self.exact_shot(&per_shot[i..j], idle_by_shot.get(&s).unwrap_or(&none), rng);
            out[s * nc..(s + 1) * nc].copy_from_slice(&row);
            done.insert(s);
            i = j;
        }
        // exact shots made exact only by an idle-leak event (no emission entry)
        for (&s, il) in &idle_by_shot {
            if !done.contains(&s) {
                let row = self.exact_shot(&[], il, rng);
                out[s * nc..(s + 1) * nc].copy_from_slice(&row);
            }
        }
        out
    }

    fn exact_shot(&self, evs: &[(usize, usize, Ev)], idle: &[(usize, usize, u8)], rng: &mut Rng) -> Vec<u8> {
        if self.circ.n_qubits <= 63 {
            self.exact_shot_with(evs, idle, rng, PTab::new(self.circ.n_qubits))
        } else {
            self.exact_shot_with(evs, idle, rng, route::WTab::new(self.circ.n_qubits))
        }
    }

    fn exact_shot_with(&self, evs: &[(usize, usize, Ev)], idle: &[(usize, usize, u8)], rng: &mut Rng, mut t: impl Tab) -> Vec<u8> {
        let m = &*self.m;
        let mut rec = vec![0u8; self.circ.n_cbits];
        let mut leaked = vec![false; self.circ.n_qubits]; // fresh per shot
        let mut k = 0usize;
        let mut buf = vec![];
        for (oi, op) in self.circ.ops.iter().enumerate() {
            let ev = if k < evs.len() && evs[k].1 == oi {
                k += 1;
                Some(evs[k - 1].2)
            } else {
                None
            };
            for &(q, p) in &self.idle_before[oi] {
                if !leaked[q] && rng::occurs(rng, p) {
                    Self::z(&mut t, q);
                }
            }
            match *op {
                Op::Measure(q, c) => {
                    if m.xt_on {
                        for &(_, v, _) in idle.iter().filter(|e| e.0 == oi && e.2 == 9) {
                            if leaked[v] && !(cfg!(feature = "mutants") && m.mutant == 3) {
                                continue;
                            }
                            let r = rng.next_u64() & 1 == 1;
                            let o = t.meas(v, r);
                            let g = &m.xt_w[o as usize];
                            match rng::pick(rng, g) {
                                1 => Self::x_if(&mut t, v, true),
                                2 => self.leak(&mut t, &mut leaked, v, rng),
                                _ => {}
                            }
                        }
                    } else if m.meas_crosstalk_p > 0.0 {
                        for v in 0..self.circ.n_qubits {
                            if v != q && !leaked[v] && rng::occurs(rng, m.meas_crosstalk_p) && rng::occurs(rng, 0.5) {
                                Self::z(&mut t, v);
                            }
                        }
                    }
                    if leaked[q] {
                        // leaked MZ returns 1, then the p_meas_1 flip; MZ keeps the qubit leaked
                        rec[c] = (!rng::occurs(rng, m.p_meas_1)) as u8;
                    } else {
                        let r = rng.next_u64() & 1 == 1;
                        let o = t.meas(q, r);
                        let flip = if o { rng::occurs(rng, m.p_meas_1) } else { rng::occurs(rng, m.p_meas_0) };
                        rec[c] = (o ^ flip) as u8;
                    }
                }
                Op::Reset(q) => {
                    leaked[q] = false; // preparation unleaks
                    let r = rng.next_u64() & 1 == 1;
                    let o = t.meas(q, r);
                    if m.prep_leak_ratio > 0.0 {
                        Self::x_if(&mut t, q, o);
                        if let Some(e) = ev {
                            if e.pa == 4 {
                                self.leak(&mut t, &mut leaked, q, rng);
                            } else {
                                Self::x_if(&mut t, q, true);
                            }
                        }
                    } else {
                        let x = o ^ rng::occurs(rng, m.p_prep);
                        Self::x_if(&mut t, q, x);
                    }
                    for &v in &self.prep_victims[oi] {
                        if !leaked[v] && rng::occurs(rng, m.prep_crosstalk_p) && rng::occurs(rng, 0.5) {
                            Self::z(&mut t, v);
                        }
                    }
                }
                Op::Barrier => {}
                _ => {
                    let (a, b) = Self::op_qubits(op);
                    let two = b != usize::MAX;
                    let lk = if cfg!(feature = "mutants") && m.mutant == 2 { leaked[a] } else { leaked[a] || (two && leaked[b]) };
                    if cfg!(feature = "mutants") && m.mutant == 4 && two && !self.quiet[oi] {
                        // M4: the same idle noise, but applied BEFORE the gate
                        if m.general_idle() {
                            for &(_, q, c) in idle.iter().filter(|e| e.0 == oi) {
                                if leaked[q] {
                                    continue;
                                }
                                if c == 4 {
                                    self.leak(&mut t, &mut leaked, q, rng);
                                } else {
                                    buf.clear();
                                    pauli_prims(q, c, &mut buf);
                                    for &p in &buf {
                                        t.app(p);
                                    }
                                }
                            }
                        } else {
                            for q in [a, b] {
                                for p in [m.idle_after_2q_linear_p, m.idle_after_2q_sin2_p] {
                                    if p > 0.0 && !leaked[q] && rng::occurs(rng, p) {
                                        Self::z(&mut t, q);
                                    }
                                }
                            }
                        }
                    }
                    match ev {
                        None => {
                            if !lk {
                                for &p in &self.lowered[oi] {
                                    t.app(p);
                                }
                            }
                        }
                        Some(e) if e.emission && lk => {
                            // emission on a pair with a leaked operand: seep draw per leaked operand, gate skipped
                            let sp = if two { m.p2_seepage_prob } else { m.p1_seepage_prob };
                            for q in [a, b] {
                                if q != usize::MAX && leaked[q] && rng::occurs(rng, sp) {
                                    leaked[q] = false;
                                    Self::pz(&mut t, q, rng);
                                    if cfg!(feature = "mutants") && m.mutant == 1 {
                                        Self::x_if(&mut t, q, true);
                                    } else {
                                        Self::random_pauli_or_none(&mut t, q, rng);
                                    }
                                }
                            }
                        }
                        Some(e) if e.emission => {
                            // gate removed; leaks first (a then b), then Paulis on the other legs
                            let (la, lb) = if cfg!(feature = "mutants") && m.mutant == 6 { (e.pb, e.pa) } else { (e.pa, e.pb) };
                            for (q, l) in [(a, la), (b, lb)] {
                                if q != usize::MAX && l == 4 {
                                    self.leak(&mut t, &mut leaked, q, rng);
                                }
                            }
                            buf.clear();
                            for (q, l) in [(a, la), (b, lb)] {
                                if q != usize::MAX && l < 4 {
                                    pauli_prims(q, l, &mut buf);
                                }
                            }
                            for &p in &buf {
                                t.app(p);
                            }
                        }
                        Some(_) if lk => {} // Pauli branch on a leaked pair: nothing
                        Some(e) => {
                            for &p in &self.lowered[oi] {
                                t.app(p);
                            }
                            buf.clear();
                            pauli_prims(a, e.pa, &mut buf);
                            if two {
                                pauli_prims(b, e.pb, &mut buf);
                            }
                            for &p in &buf {
                                t.app(p);
                            }
                        }
                    }
                    if two && !self.quiet[oi] && m.general_idle() && !(cfg!(feature = "mutants") && m.mutant == 4) {
                        for &(_, q, c) in idle.iter().filter(|e| e.0 == oi) {
                            if leaked[q] {
                                continue;
                            }
                            if c == 4 {
                                self.leak(&mut t, &mut leaked, q, rng);
                            } else {
                                buf.clear();
                                pauli_prims(q, c, &mut buf);
                                for &p in &buf {
                                    t.app(p);
                                }
                            }
                        }
                    } else if two && !self.quiet[oi] && !(cfg!(feature = "mutants") && m.mutant == 4) {
                        for q in [a, b] {
                            for p in [m.idle_after_2q_linear_p, m.idle_after_2q_sin2_p] {
                                if p > 0.0 && !leaked[q] && rng::occurs(rng, p) {
                                    Self::z(&mut t, q);
                                }
                            }
                        }
                    }
                }
            }
        }
        rec
    }

    fn z(t: &mut impl Tab, q: usize) {
        let mut v = vec![];
        pauli_prims(q, 3, &mut v);
        for p in v {
            t.app(p);
        }
    }

    fn x_if(t: &mut impl Tab, q: usize, on: bool) {
        if on {
            for p in lower(&Op::G1(G1::X, q)).unwrap() {
                t.app(p);
            }
        }
    }

    /// PZ: projective reset to |0> (measure with a random bit, then conditional X); collapses partners.
    fn pz(t: &mut impl Tab, q: usize, rng: &mut Rng) {
        let r = rng.next_u64() & 1 == 1;
        let o = t.meas(q, r);
        Self::x_if(t, q, o);
    }

    /// noise_rng.rs random_pauli_or_none: uniform over {none, X, Y, Z}.
    fn random_pauli_or_none(t: &mut impl Tab, q: usize, rng: &mut Rng) {
        let k = (rng.next_u64() % 4) as u8;
        let mut v = vec![];
        pauli_prims(q, k, &mut v);
        for p in v {
            t.app(p);
        }
    }

    /// general.rs leak(): with prob leakage_scale mark leaked + PZ, else uniform {none, X, Y, Z}.
    fn leak(&self, t: &mut impl Tab, leaked: &mut [bool], q: usize, rng: &mut Rng) {
        if self.m.leakage_scale >= 1.0 || rng::occurs(rng, self.m.leakage_scale) {
            leaked[q] = true;
            Self::pz(t, q, rng);
        } else if !(cfg!(feature = "mutants") && self.m.mutant == 5) {
            Self::random_pauli_or_none(t, q, rng);
        }
    }
}

const BLOCK: usize = 4096; // fixed => output independent of thread count
/// Limits that keep the memory for events and crosstalk lists within a few GB.
const MAX_VICTIMS: usize = 1 << 26;
const MAX_BLOCK_EVENTS: f64 = 1e8;
const MAX_REPORT_EVENTS: f64 = 3e7;

/// Row-major [shots][n_cbits] bits under the documented-model layer described in the module docs.
pub fn run_qtm(circ: &Circuit, m: &QtmModel, shots: usize, seed: u64) -> Result<Vec<u8>, String> {
    run_rows(circ, m, shots, seed, false)
}

/// The same records bit-packed: ceil(n_cbits / 8) bytes per shot, bit c of a shot in byte c / 8, least significant first.
pub fn run_qtm_packed(circ: &Circuit, m: &QtmModel, shots: usize, seed: u64) -> Result<Vec<u8>, String> {
    run_rows(circ, m, shots, seed, true)
}

fn run_rows(circ: &Circuit, m: &QtmModel, shots: usize, seed: u64, packed: bool) -> Result<Vec<u8>, String> {
    let s = Sampler::new(circ, m)?;
    shots.checked_mul(s.row_bytes(packed)).ok_or("too many shots")?;
    Ok(s.sample(shots, seed, packed))
}

/// A circuit and a noise model prepared once, for any number of `sample` calls.
pub struct Sampler {
    plan: QtmPlan,
    /// None: the old per-shot tableau route was asked for
    rt: Option<route::Router>,
}

impl Sampler {
    pub fn new(circ: &Circuit, m: &QtmModel) -> Result<Sampler, String> {
        let plan = QtmPlan::new(circ, m)?;
        let mean = plan.events_per_shot();
        if mean * BLOCK as f64 > MAX_BLOCK_EVENTS {
            return Err(format!(
                "too much noise for a circuit of this size: about {mean:.0} errors per shot, the limit is {:.0}",
                MAX_BLOCK_EVENTS / BLOCK as f64
            ));
        }
        let rt = (!m.tableau_route()).then(|| route::Router::new(&plan, m.certificate, m.algebraic_reference, m.parity_route));
        Ok(Sampler { plan, rt })
    }
    pub fn n_cbits(&self) -> usize {
        self.plan.circ.n_cbits
    }
    /// One row per shot: n_cbits bytes, or ceil(n_cbits / 8) bytes with `packed`. The same seed gives the same shots.
    pub fn sample(&self, shots: usize, seed: u64, packed: bool) -> Vec<u8> {
        let mut out = vec![0u8; shots * self.row_bytes(packed)];
        self.sample_into(&mut out, seed, packed);
        out
    }
    /// Bytes of one shot.
    pub fn row_bytes(&self, packed: bool) -> usize {
        let nc = self.plan.circ.n_cbits;
        if packed { nc.div_ceil(8) } else { nc }
    }
    /// `sample` into memory of the caller, whatever it held before; out.len() / row_bytes shots.
    pub fn sample_into(&self, out: &mut [u8], seed: u64, packed: bool) {
        let (nc, stride) = (self.plan.circ.n_cbits, self.row_bytes(packed));
        if out.is_empty() {
            return;
        }
        assert_eq!(out.len() % stride, 0);
        out.par_chunks_mut(BLOCK * stride).enumerate().for_each(|(bi, blk)| {
            let here = blk.len() / stride;
            if let Some(rt) = &self.rt {
                let mut rng = rng::stream(seed, bi as u64, 11);
                if self.plan.block_rows(rt, &mut rng, packed, blk) {
                    return;
                }
                let (rec, _) = self.plan.block_frame(rt, here, &mut rng);
                route::write_rows(&rec, nc, here.div_ceil(64), packed, blk);
                route::recycle(rec);
                return;
            }
            let mut rng = rng::stream(seed, bi as u64, 7);
            let r = self.plan.block(here, &mut rng);
            if packed {
                blk.fill(0);
                for (row, bits) in blk.chunks_exact_mut(stride).zip(r.chunks_exact(nc)) {
                    bits.iter().enumerate().for_each(|(c, &b)| row[c / 8] |= b << (c % 8));
                }
            } else {
                blk.copy_from_slice(&r);
            }
        });
    }
}

/// The report functions below work on all shots at once: limits for the shots and for the bytes of their packed records.
pub const MAX_REPORT_SHOTS: usize = 10_000_000;
const MAX_REPORT_BYTES: usize = 2 << 30;

fn report_shots(circ: &Circuit, shots: usize) -> Result<(), String> {
    if shots == 0 || shots > MAX_REPORT_SHOTS {
        return Err(format!("shots must be between 1 and {MAX_REPORT_SHOTS} here"));
    }
    let bytes = shots.div_ceil(64).saturating_mul(8).saturating_mul(circ.n_cbits.max(2 * circ.n_qubits));
    if bytes > MAX_REPORT_BYTES {
        Err(format!("too many shots here for a circuit of this size ({bytes} bytes of records)"))
    } else {
        Ok(())
    }
}

fn report_plan(circ: &Circuit, m: &QtmModel, shots: usize) -> Result<QtmPlan, String> {
    report_shots(circ, shots)?;
    let plan = QtmPlan::new(circ, m)?;
    let events = plan.events_per_shot() * shots as f64;
    if events > MAX_REPORT_EVENTS {
        Err(format!("too many shots here for this much noise (about {events:.2e} errors, the limit is {MAX_REPORT_EVENTS:.0e})"))
    } else {
        Ok(plan)
    }
}

/// Fraction of shots that needed a tableau run of their own (for reporting).
pub fn exact_fraction(circ: &Circuit, m: &QtmModel, shots: usize, seed: u64) -> Result<f64, String> {
    let plan = report_plan(circ, m, shots)?;
    let mut rng = rng::stream(seed, 0, 9);
    if m.tableau_route() {
        let (_, ex, _) = plan.sample_events(shots, &mut rng);
        return Ok(ex.iter().filter(|&&b| b).count() as f64 / shots as f64);
    }
    let rt = route::Router::new(&plan, m.certificate, m.algebraic_reference, m.parity_route);
    let (_, st) = plan.block_frame(&rt, shots, &mut rng);
    Ok((st.pattern + st.tableau) as f64 / shots as f64)
}

/// Route report: (certified, shots covered by the certificate or the algebraic test, shots with their own reference run,
/// per-shot tableau shots).
pub fn route_stats(circ: &Circuit, m: &QtmModel, shots: usize, seed: u64) -> Result<(bool, usize, usize, usize), String> {
    let plan = report_plan(circ, m, shots)?;
    if m.tableau_route() {
        let (_, ex, _) = plan.sample_events(shots, &mut rng::stream(seed, 0, 9));
        return Ok((false, 0, 0, ex.iter().filter(|&&b| b).count()));
    }
    let rt = route::Router::new(&plan, m.certificate, m.algebraic_reference, m.parity_route);
    let mut rng = rng::stream(seed, 0, 9);
    let (_, st) = plan.block_frame(&rt, shots, &mut rng);
    Ok((rt.cert.is_some(), st.covered, st.pattern, st.tableau))
}

/// Check of the frame route: replay shots in a tableau with the same events, forcing the recorded outcomes.
/// Returns (shots with a non-Pauli event, deterministic outcomes checked, mismatches). `spoil` damages the certificate
/// (positive control: mismatches must appear).
pub fn replay_check(circ: &Circuit, m: &QtmModel, shots: usize, seed: u64, spoil: bool) -> Result<(usize, usize, usize), String> {
    let plan = report_plan(circ, m, shots)?;
    if m.tableau_route() {
        return Err("replay check: it checks the fast route, which exact_emission_shots and exact_leak_shots switch off".into());
    }
    let mut rt = route::Router::new(&plan, m.certificate, m.algebraic_reference, m.parity_route);
    if spoil {
        rt.spoil();
    }
    let mut rng = rng::stream(seed, 0, 13);
    let a = plan.replay(&rt, shots, &mut rng, false)?;
    if !rt.has_parity() || spoil {
        return Ok(a);
    }
    // the parity route: every shot is replayed, Pauli-only ones included
    let b = plan.replay(&rt, shots, &mut rng, true)?;
    Ok((a.0 + b.0, a.1 + b.1, a.2 + b.2))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::Rng as _;

    #[test]
    fn impossible_noise_is_an_error() {
        for s in [
            r#"{"p1":1.5}"#,
            r#"{"p2":-0.1}"#,
            r#"{"p1":0.1,"p1_emission_ratio":5}"#,
            r#"{"p_meas_0":2}"#,
            r#"{"p_prep":-1}"#,
            r#"{"p1":0.1,"scale":-1}"#,
            r#"{"p1":0.1,"scale":20}"#,
            r#"{"average_p1":0.9}"#,
            r#"{"p1_pauli_model":{"X":-1,"Y":3}}"#,
            r#"{"p1_pauli_model":{"X":1e308,"Y":1e308}}"#,
            r#"{"p2_emission_model":{"XX":-1,"LL":3}}"#,
            r#"{"p2_pauli_model":{"IX":1e308,"ZZ":1e308}}"#,
            r#"{"idle_after_2q_sin2_p":1.0,"idle_after_2q_sin2_axes":{"X":1.5e308}}"#,
            r#"{"max_2q_per_round":1e300}"#,
            r#"{"p2":0.1,"angle_a":-5}"#,
            r#"{"p2":0.5,"angle_d":3}"#,
            r#"{"angle_power":-1}"#,
            r#"{"leakage_scale":2}"#,
            r#"{"p1":"a"}"#,
            r#"{"nope":1}"#,
            "[]",
            "",
        ] {
            assert!(QtmModel::from_json(s).is_err(), "{s}");
        }
        for s in [
            "{}",
            r#"{"p1":1,"p2":1,"p_meas_0":1,"p_meas_1":1,"p_prep":1}"#,
            r#"{"p1":0.1,"scale":10}"#,
            r#"{"p2":0.1,"angle_a":1.2,"angle_b":0.1,"angle_c":-0.5,"angle_d":0.6}"#,
        ] {
            assert!(QtmModel::from_json(s).is_ok(), "{s}");
        }
    }

    /// Packed tableau must give identical outcomes to the reference tableau for the same random-outcome bits.
    #[test]
    fn ptab_equals_tableau() {
        let mut g = rng::stream(42, 0, 0);
        for case in 0..300 {
            let n = 1 + (case % 40);
            let mut a = Tableau::new(n);
            let mut b = PTab::new(n);
            for _ in 0..(20 * n) {
                let r = g.random_range(0..10);
                if r < 7 {
                    let q = g.random_range(0..n);
                    let p = match g.random_range(0..3) {
                        0 => Prim::H(q),
                        1 => Prim::S(q),
                        _ => {
                            if n < 2 {
                                Prim::H(q)
                            } else {
                                let mut t = g.random_range(0..n);
                                while t == q {
                                    t = g.random_range(0..n);
                                }
                                Prim::Cx(q, t)
                            }
                        }
                    };
                    a.apply(p);
                    b.apply(p);
                } else {
                    let q = g.random_range(0..n);
                    let rb = g.random_range(0..2) == 1;
                    let (oa, _) = a.measure_with(q, rb);
                    let ob = b.measure_with(q, rb);
                    assert_eq!(oa, ob, "case {case} n {n}");
                }
            }
        }
    }

    /// prims_as_pauli on known gates: Pauli-equal gates give their Pauli, every other gate gives None.
    #[test]
    fn removed_gate_pauli_codes() {
        use std::f64::consts::PI;
        let one = |g: G1| prims_as_pauli(&lower(&Op::G1(g, 3)).unwrap(), 3, usize::MAX);
        let two = |op: Op| {
            let (a, b) = QtmPlan::op_qubits(&op);
            prims_as_pauli(&lower(&op).unwrap(), a, b)
        };
        assert_eq!(one(G1::X), Some((1, 0)));
        assert_eq!(one(G1::Y), Some((2, 0)));
        assert_eq!(one(G1::Z), Some((3, 0)));
        assert_eq!(one(G1::Rx(PI)), Some((1, 0)));
        assert_eq!(one(G1::Ry(PI)), Some((2, 0)));
        assert_eq!(one(G1::Rz(PI)), Some((3, 0)));
        assert_eq!(one(G1::Rx(-PI)), Some((1, 0)));
        assert_eq!(one(G1::Rx(2.0 * PI)), Some((0, 0)));
        assert_eq!(one(G1::Rz(0.0)), Some((0, 0)));
        for g in [G1::H, G1::S, G1::Sdg, G1::Rx(PI / 2.0), G1::Ry(PI / 2.0), G1::Rz(PI / 2.0), G1::Rx(3.5 * PI), G1::Ry(1.5 * PI)] {
            assert_eq!(one(g), None, "{g:?}");
        }
        assert_eq!(two(Op::Rzz(0.0, 2, 5)), Some((0, 0)));
        assert_eq!(two(Op::Rzz(PI, 2, 5)), Some((3, 3)));
        assert_eq!(two(Op::Rzz(PI / 2.0, 2, 5)), None);
        assert_eq!(two(Op::Zz(2, 5)), None);
        assert_eq!(two(Op::Cx(2, 5)), None);
        assert_eq!(two(Op::Cx(5, 2)), None);
    }
}
