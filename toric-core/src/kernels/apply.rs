use crate::gates::Gate;
use crate::state::StateVector;
use num_complex::Complex64;
use std::f64::consts::PI;

pub(crate) fn apply_1q_masked(state: &mut StateVector, c: Option<&[usize]>, t: usize, g: Gate) {
    // Fast paths
    match g {
        Gate::I => (),
        Gate::RZ(theta) => {
            let z = Complex64::new(0.0, theta / 2.0).exp();
            let z_c = z.conj();
            let n = state.size();
            let t_mask = 1 << t;
            let amps = state.mut_amplitudes();
            let apply_rz = |i0: usize| {
                amps[i0] *= z_c;
                amps[i0 | t_mask] *= z
            };
            fast_1q_iteration(n, t, c, apply_rz);
        }
        Gate::P(phi) => {
            let phase = Complex64::new(0.0, phi).exp();
            let n = state.size();
            let amps = state.mut_amplitudes();
            let t_mask = 1 << t;
            let apply_p = |i0: usize| {
                amps[i0 | t_mask] *= phase;
            };
            fast_1q_iteration(n, t, c, apply_p);
        }
        Gate::S => {
            let img = Complex64::new(0.0, 1.0);
            let n = state.size();
            let amps = state.mut_amplitudes();
            let t_mask = 1 << t;
            let apply_s = |i0: usize| {
                amps[i0 | t_mask] *= img;
            };
            fast_1q_iteration(n, t, c, apply_s);
        }
        Gate::Sdg => {
            let img = Complex64::new(0.0, -1.0);
            let n = state.size();
            let amps = state.mut_amplitudes();
            let t_mask = 1 << t;
            let apply_s = |i0: usize| {
                amps[i0 | t_mask] *= img;
            };
            fast_1q_iteration(n, t, c, apply_s);
        }
        Gate::T => {
            let z = Complex64::new(0.0, PI / 4.0).exp();
            let n = state.size();
            let amps = state.mut_amplitudes();
            let t_mask = 1 << t;
            let apply_t = |i0: usize| {
                amps[i0 | t_mask] *= z;
            };
            fast_1q_iteration(n, t, c, apply_t);
        }
        Gate::Tdg => {
            let z = Complex64::new(0.0, -PI / 4.0).exp();
            let n = state.size();
            let amps = state.mut_amplitudes();
            let t_mask = 1 << t;
            let apply_t = |i0: usize| {
                amps[i0 | t_mask] *= z;
            };
            fast_1q_iteration(n, t, c, apply_t);
        }
        Gate::X => {
            let n = state.size();
            let amps = state.mut_amplitudes();
            let t_mask = 1 << t;
            let apply_x = |i0: usize| amps.swap(i0, i0 | t_mask);
            fast_1q_iteration(n, t, c, apply_x);
        }
        Gate::Y => {
            let img = Complex64::new(0.0, 1.0);
            let img_conj = img.conj();
            let n = state.size();
            let amps = state.mut_amplitudes();
            let t_mask = 1 << t;
            let apply_y = |i0: usize| {
                amps.swap(i0, i0 | t_mask);
                amps[i0] *= img_conj;
                amps[i0 | t_mask] *= img;
            };
            fast_1q_iteration(n, t, c, apply_y);
        }
        Gate::Z => {
            let n = state.size();
            let amps = state.mut_amplitudes();
            let t_mask = 1 << t;
            let apply_z = |i0: usize| amps[i0 | t_mask] *= -1.0;
            fast_1q_iteration(n, t, c, apply_z);
        }
        Gate::H
        | Gate::RX(_)
        | Gate::RY(_)
        | Gate::U(_, _, _)
        | Gate::Xsqr
        | Gate::XsqrDg
        | Gate::Matrix1(_) => {
            let u = g.matrix1().unwrap();
            let n = state.size();
            let amps = state.mut_amplitudes();
            let t_mask = 1 << t;
            let apply_generic = |i0: usize| {
                let (a0, a1) = (amps[i0], amps[i0 | t_mask]);
                amps[i0] = u[0][0] * a0 + u[0][1] * a1;
                amps[i0 | t_mask] = u[1][0] * a0 + u[1][1] * a1;
            };
            fast_1q_iteration(n, t, c, apply_generic);
        }
        // Two qubit gates.
        Gate::I2 | Gate::Swap | Gate::ISwap | Gate::ISwapDg | Gate::Matrix2(_) => (),
    }
}

pub(crate) fn apply_2q_masked(
    state: &mut StateVector,
    c: Option<&[usize]>,
    t: [usize; 2],
    g: Gate,
) {
    match g {
        Gate::H
        | Gate::I
        | Gate::S
        | Gate::Sdg
        | Gate::X
        | Gate::Xsqr
        | Gate::XsqrDg
        | Gate::Y
        | Gate::Z
        | Gate::T
        | Gate::Tdg
        | Gate::U(_, _, _)
        | Gate::RX(_)
        | Gate::RY(_)
        | Gate::RZ(_)
        | Gate::P(_)
        | Gate::Matrix1(_) => (),
        Gate::I2 => (),
        Gate::Swap | Gate::ISwap | Gate::ISwapDg => {
            let n = state.size();
            let amps = state.mut_amplitudes();
            let factor = match g {
                Gate::Swap => Complex64::new(1.0, 0.0),
                Gate::ISwap => Complex64::new(0.0, 1.0),
                Gate::ISwapDg => Complex64::new(0.0, -1.0),
                _ => unreachable!("Gate should always be a swap gate"),
            };
            let t1_mask = 1usize << t[0];
            let t2_mask = 1usize << t[1];
            let apply_gate = |i: usize| {
                if factor == Complex64::new(1.0, 0.0) {
                    amps.swap(i | t1_mask, i | t2_mask);
                } else {
                    amps.swap(i | t1_mask, i | t2_mask);
                    amps[i | t1_mask] *= factor;
                    amps[i | t2_mask] *= factor;
                }
            };
            fast_2q_iteration(n, t, c, apply_gate);
        }
        Gate::Matrix2(u) => {
            let t1_mask = 1 << t[0];
            let t2_mask = 1 << t[1];
            let n = state.size();
            let amps = state.mut_amplitudes();
            let apply_gate = |i: usize| {
                let (a0, a1, a2, a3) = (
                    amps[i],
                    amps[i | t1_mask],
                    amps[i | t2_mask],
                    amps[i | t1_mask | t2_mask],
                );
                amps[i] = u[0][0] * a0 + u[0][1] * a1 + u[0][2] * a2 + u[0][3] * a3;
                amps[i | t1_mask] = u[1][0] * a0 + u[1][1] * a1 + u[1][2] * a2 + u[1][3] * a3;
                amps[i | t2_mask] = u[2][0] * a0 + u[2][1] * a1 + u[2][2] * a2 + u[2][3] * a3;
                amps[i | t1_mask | t2_mask] =
                    u[3][0] * a0 + u[3][1] * a1 + u[3][2] * a2 + u[3][3] * a3;
            };
            fast_2q_iteration(n, t, c, apply_gate);
        }
    }
}

/// Iterates through amplitudes and applies closure `apply_gate`.
/// The closure `apply_gate` receives all indices of the `StateVector`'s
/// amplitudes for which all control qubits are set to 1 and the target qubit
/// is set to 0.
/// This iteration mechanism avoids checking amplitudes which are excluded by
/// the control qubits `c`. The more control qubits |C| the bigger the
/// reduction. Instead of iterating through 2^n, it only iterates through
/// 2^(n - 1 - |C|) amplitudes.
fn fast_1q_iteration(n: usize, t: usize, c: Option<&[usize]>, mut apply_gate: impl FnMut(usize)) {
    assert!(t < n, "Only {0} qubits in system", n);
    if let Some(controls) = c {
        for i in controls {
            assert!(*i != t, "Control qubit must differ from target qubit");
            assert!(*i < n, "Only {0} qubits in system", n);
        }
    }
    let c_mask: usize = match c {
        Some(controls) => controls.iter().fold(0, |m, &i| m | 1 << i),
        None => 0,
    };
    let state_len = 1 << n;
    let t_mask = 1 << t;
    let f = usize::MAX ^ c_mask ^ t_mask;
    let mut s = 0;
    loop {
        apply_gate(s | c_mask);
        s = ((s | c_mask | t_mask) + 1) & f;
        if s == state_len {
            break;
        }
    }
}

/// Iterates through amplitudes and applies 2-qubit gate `apply_gate`.
/// The closure `apply_gate` receives all indices of the `StateVector`'s
/// amplitudes for which all control qubits are set to 1 and all the target
/// qubits are set to 0.
/// This iteration mechanism avoids checking amplitudes which are excluded by
/// the control qubits `c`. The more control qubits |C| the bigger the
/// improvement. Instead of iterating through 2^n, it only iterates through
/// 2^(n - 2 - |C|) amplitudes.
fn fast_2q_iteration(
    n: usize,
    t: [usize; 2],
    c: Option<&[usize]>,
    mut apply_gate: impl FnMut(usize),
) {
    assert!(t[0] < n && t[1] < n, "Only {0} qubits in system", n);
    assert!(t[0] != t[1], "Target qubits must differ");
    if let Some(controls) = c {
        for i in controls {
            assert!(
                *i != t[0] && *i != t[1],
                "Control qubits must differ from target qubits"
            );
            assert!(*i < n, "Only {0} qubits in system", n);
        }
    }
    let state_len = 1 << n;
    let t1_mask = 1 << t[0];
    let t2_mask = 1 << t[1];
    let c_mask: usize = match c {
        Some(controls) => controls.iter().fold(0, |m, &i| m | 1 << i),
        None => 0,
    };
    let f = usize::MAX ^ c_mask ^ t1_mask ^ t2_mask;
    let mut s = 0;
    loop {
        apply_gate(s | c_mask);
        s = ((s | c_mask | t1_mask | t2_mask) + 1) & f;
        if s == state_len {
            break;
        }
    }
}
