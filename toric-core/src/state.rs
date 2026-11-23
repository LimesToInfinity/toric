use crate::gates::Gate;
use crate::kernels;
use num_complex::Complex64;
use rand_core::Rng;

#[derive(Clone, Debug, PartialEq)]
/// A quantum state vector with `n` qubits and `2^n` amplitudes.
pub struct StateVector {
    n: usize,
    amps: Vec<Complex64>,
}

/// A quantum state vector in little Endian form
impl StateVector {
    pub const MAX_QUBITS: usize = 30;

    /// Creates a new `StateVector` with `n` qubits and sets amplitude at
    /// `index` to `1`.
    pub fn basis(n: usize, index: usize) -> Self {
        assert!(n <= Self::MAX_QUBITS, "Too many qubits: {n}");
        assert!(index < 1 << n);
        let mut amps = vec![Complex64::new(0.0, 0.0); 1 << n];
        amps[index] = Complex64::new(1.0, 0.0);
        Self { n, amps }
    }

    /// Getter function: Returns number of qubits in `StateVector`.
    pub fn size(&self) -> usize {
        self.n
    }

    /// Getter function: Returns reference to the amplitudes (`amps`) of
    /// `StateVector`.
    pub fn amplitudes(&self) -> &[Complex64] {
        &self.amps[..]
    }

    /// Getter function: Returns mutable reference to the amplitudes (`amps`) of
    /// `StateVector`.
    pub(crate) fn mut_amplitudes(&mut self) -> &mut [Complex64] {
        &mut self.amps[..]
    }

    /// Creates a new `StateVector` with `n` qubits and probability of `1` for
    /// the state `|0...0>`.
    pub fn new(n: usize) -> Self {
        Self::basis(n, 0)
    }

    /// Measures qubit `q` in the Z-Basis and use a random `seed` to collapse
    /// the state. Renormalizes the other states afterwards.
    pub fn measure(&mut self, q: usize, rng: &mut impl Rng) -> bool {
        assert!(q < self.n, "Only {0} qubits in system", self.n);
        let m_mask = 1usize << q;
        let (p0, p1) = kernels::measure::calc_probabilities(&self.amps, m_mask);
        let k = (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64;
        let outcome = k < p1 / (p0 + p1);
        let renorm = if outcome { p1 } else { p0 }.sqrt();
        kernels::measure::collapse(&mut self.amps, m_mask, outcome, renorm);
        outcome
    }

    /// Applies 1-qubit gate `g` to qubit `t` respecting potential control
    /// qubits `c`. All control qubits `c` have to be in state 1, for the gate
    /// `g` to be applied to target qubit `t`.
    /// # Examples
    /// ```
    /// // Applying a Hadamard gate to a single qubit.
    /// # use toric_core::gates::Gate;
    /// # use toric_core::state::StateVector;
    /// # use num_complex::Complex64;
    /// # use std::f64::consts::FRAC_1_SQRT_2;
    /// let mut sv = StateVector::new(1);
    /// sv.apply_1q(&[], 0, Gate::H);
    /// assert_eq!(*sv.amplitudes(), vec![Complex64::new(FRAC_1_SQRT_2, 0.0); 2]);
    /// ```
    pub fn apply_1q(&mut self, c: &[usize], t: usize, g: Gate) {
        let n = self.size();
        assert!(
            g.arity() == 1,
            "Gate arity must be one but is {0}!",
            g.arity()
        );
        assert!(t < n, "Only {0} qubits in system", n);
        for i in c {
            assert!(*i != t, "Control qubit must differ from target qubit");
            assert!(*i < n, "Only {0} qubits in system", n);
        }
        kernels::apply::apply_1q_masked(self, c, t, g);
    }

    /// Applies 1-qubit gate `g` to qubit `t` respecting potential control
    /// qubits `c`. All control qubits `c` have to be in state 1, for the gate
    /// `g` to be applied to target qubit `t`.
    pub fn apply_2q(&mut self, c: &[usize], t: [usize; 2], g: Gate) {
        let n = self.size();
        assert!(
            g.arity() == 2,
            "Gate arity must be two but is {0}!",
            g.arity()
        );
        assert!(t[0] < n && t[1] < n, "Only {0} qubits in system", n);
        assert!(t[0] != t[1], "Target qubits must differ");
        for i in c {
            assert!(
                *i != t[0] && *i != t[1],
                "Control qubits must differ from target qubits"
            );
            assert!(*i < n, "Only {0} qubits in system", n);
        }
        kernels::apply::apply_2q_masked(self, c, t, g);
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use rand_chacha::ChaCha8Rng;
    use rand_chacha::rand_core::SeedableRng;
    use std::f64::consts::{FRAC_1_SQRT_2, PI};

    #[test]
    fn fast_paths_h() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::H);
        let sv_check = vec![
            Complex64::new(FRAC_1_SQRT_2, 0.0),
            Complex64::new(0.0, 0.0),
            Complex64::new(FRAC_1_SQRT_2, 0.0),
            Complex64::new(0.0, 0.0),
        ];
        assert!(sv.amps == sv_check);
    }

    #[test]
    fn fast_paths_rx() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::RX(PI));
        let sv_check = vec![
            Complex64::new(0.0, -1.0 / 2.0),
            Complex64::new(0.0, -1.0 / 2.0),
            Complex64::new(0.0, -1.0 / 2.0),
            Complex64::new(0.0, -1.0 / 2.0),
        ];
        let amp_diff: f64 = sv_check
            .into_iter()
            .enumerate()
            .map(|(i, x)| (x - sv.amplitudes()[i]).norm())
            .sum();

        assert!(amp_diff < 1e-15);
    }

    #[test]
    fn fast_paths_ry() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::RY(PI));
        let sv_check = vec![
            Complex64::new(-1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        let amp_diff: f64 = sv_check
            .into_iter()
            .enumerate()
            .map(|(i, x)| (x - sv.amplitudes()[i]).norm())
            .sum();

        assert!(amp_diff < 1e-15);
    }

    #[test]
    fn fast_paths_rz() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::RZ(PI));
        let sv_check = vec![
            Complex64::new(0.0, -1.0 / 2.0),
            Complex64::new(0.0, 1.0 / 2.0),
            Complex64::new(0.0, -1.0 / 2.0),
            Complex64::new(0.0, 1.0 / 2.0),
        ];
        let amp_diff: f64 = sv_check
            .into_iter()
            .enumerate()
            .map(|(i, x)| (x - sv.amplitudes()[i]).norm())
            .sum();

        assert!(amp_diff < 1e-15);
    }

    #[test]
    fn fast_paths_p() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::P(PI / 8.0));
        let sv_check = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            1.0 / 2.0 * Complex64::new(0.0, PI / 8.0).exp(),
            Complex64::new(1.0 / 2.0, 0.0),
            1.0 / 2.0 * Complex64::new(0.0, PI / 8.0).exp(),
        ];
        assert!(sv.amps == sv_check);
    }

    #[test]
    fn fast_paths_s() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::S);
        let sv_check = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(0.0, 1.0 / 2.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(0.0, 1.0 / 2.0),
        ];
        assert!(sv.amps == sv_check);
    }

    #[test]
    fn fast_paths_sdg() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::Sdg);
        let sv_check = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(0.0, -1.0 / 2.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(0.0, -1.0 / 2.0),
        ];
        assert!(sv.amps == sv_check);
    }

    #[test]
    fn fast_paths_t() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::T);
        let sv_check = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            1.0 / 2.0 * Complex64::new(0.0, PI / 4.0).exp(),
            Complex64::new(1.0 / 2.0, 0.0),
            1.0 / 2.0 * Complex64::new(0.0, PI / 4.0).exp(),
        ];
        assert!(sv.amps == sv_check);
    }

    #[test]
    fn fast_paths_tdg() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::Tdg);
        let sv_check = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            1.0 / 2.0 * Complex64::new(0.0, -PI / 4.0).exp(),
            Complex64::new(1.0 / 2.0, 0.0),
            1.0 / 2.0 * Complex64::new(0.0, -PI / 4.0).exp(),
        ];
        assert!(sv.amps == sv_check);
    }

    #[test]
    fn fast_paths_u() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::U(PI, PI / 2.0, PI / 2.0));
        let sv_check = vec![
            Complex64::new(0.0, -1.0 / 2.0),
            Complex64::new(0.0, 1.0 / 2.0),
            Complex64::new(0.0, -1.0 / 2.0),
            Complex64::new(0.0, 1.0 / 2.0),
        ];
        let amp_diff: f64 = sv_check
            .into_iter()
            .enumerate()
            .map(|(i, x)| (x - sv.amplitudes()[i]).norm())
            .sum();

        assert!(amp_diff < 1e-15);
    }

    #[test]
    fn fast_paths_x() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(-1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::X);
        let sv_check = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
        ];
        assert!(sv.amps == sv_check);
    }

    #[test]
    fn fast_paths_xsqr() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::Xsqr);
        let sv_check = vec![
            Complex64::new(0.0, 1.0 / 2.0),
            Complex64::new(0.0, -1.0 / 2.0),
            Complex64::new(0.0, 1.0 / 2.0),
            Complex64::new(0.0, -1.0 / 2.0),
        ];
        assert!(sv.amps == sv_check);
    }

    #[test]
    fn fast_paths_xsqrdg() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::XsqrDg);
        let sv_check = vec![
            Complex64::new(0.0, -1.0 / 2.0),
            Complex64::new(0.0, 1.0 / 2.0),
            Complex64::new(0.0, -1.0 / 2.0),
            Complex64::new(0.0, 1.0 / 2.0),
        ];
        assert!(sv.amps == sv_check);
    }

    #[test]
    fn fast_paths_y() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::Y);
        let sv_check = vec![
            Complex64::new(0.0, 1.0 / 2.0),
            Complex64::new(0.0, 1.0 / 2.0),
            Complex64::new(0.0, 1.0 / 2.0),
            Complex64::new(0.0, 1.0 / 2.0),
        ];
        assert!(sv.amps == sv_check);
    }

    #[test]
    fn fast_paths_z() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(&[], 0, Gate::Z);
        let sv_check = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        assert!(sv.amps == sv_check);
    }

    #[test]
    fn fast_paths_matrix() {
        let mut sv = StateVector::new(2);
        sv.amps = vec![
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
        ];
        sv.apply_1q(
            &[],
            0,
            Gate::Matrix1([
                [Complex64::new(0.0, 0.0), Complex64::new(1.0, 0.0)],
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
            ]),
        );
        let sv_check = vec![
            Complex64::new(-1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
            Complex64::new(-1.0 / 2.0, 0.0),
            Complex64::new(1.0 / 2.0, 0.0),
        ];
        assert!(sv.amps == sv_check);
    }

    #[test]
    fn fast_paths_swap() {
        let mut sv = StateVector::basis(5, 1);
        let swapped_sv = StateVector::basis(5, 4);
        sv.apply_2q(&[], [0, 2], Gate::Swap);
        assert!(sv.amps == swapped_sv.amps);
    }

    #[test]
    fn fast_paths_controlled_swap() {
        let mut sv = StateVector::basis(3, 1);
        sv.mut_amplitudes()[2] *= Complex64::new(-1.0 / 2.0, 0.0);
        sv.mut_amplitudes()[3] *= Complex64::new(-1.0 / 2.0, 0.0);
        sv.mut_amplitudes()[4] *= Complex64::new(1.0 / 2.0, 0.0);
        sv.mut_amplitudes()[5] *= Complex64::new(1.0 / 2.0, 0.0);
        sv.apply_2q(&[0], [1, 2], Gate::Swap);
        let mut swapped_sv = StateVector::basis(3, 1);
        swapped_sv.mut_amplitudes()[2] *= Complex64::new(1.0 / 2.0, 0.0);
        swapped_sv.mut_amplitudes()[3] *= Complex64::new(1.0 / 2.0, 0.0);
        swapped_sv.mut_amplitudes()[4] *= Complex64::new(-1.0 / 2.0, 0.0);
        swapped_sv.mut_amplitudes()[5] *= Complex64::new(-1.0 / 2.0, 0.0);
        assert!(sv.amps == swapped_sv.amps);
    }

    #[test]
    fn fast_paths_iswap() {
        let mut sv = StateVector::basis(5, 1);
        let mut swapped_sv = StateVector::basis(5, 4);
        swapped_sv.mut_amplitudes()[4] *= Complex64::new(0.0, 1.0);
        sv.apply_2q(&[], [0, 2], Gate::ISwap);
        assert!(sv.amps == swapped_sv.amps);
    }

    #[test]
    fn fast_paths_iswapdg() {
        let mut sv = StateVector::basis(5, 1);
        let mut swapped_sv = StateVector::basis(5, 4);
        swapped_sv.mut_amplitudes()[4] *= Complex64::new(0.0, -1.0);
        sv.apply_2q(&[], [0, 2], Gate::ISwapDg);
        assert!(sv.amps == swapped_sv.amps);
    }

    #[test]
    fn fast_paths_matrix2() {
        let mut sv = StateVector::basis(5, 1);
        let iswapdg = [
            [
                Complex64::new(1.0, 0.0),
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, 0.0),
            ],
            [
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, -1.0),
                Complex64::new(0.0, 0.0),
            ],
            [
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, -1.0),
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, 0.0),
            ],
            [
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, 0.0),
                Complex64::new(1.0, 0.0),
            ],
        ];
        let mut swapped_sv = StateVector::basis(5, 4);
        swapped_sv.mut_amplitudes()[4] *= Complex64::new(0.0, -1.0);
        sv.apply_2q(&[], [0, 2], Gate::Matrix2(iswapdg));
        assert!(sv.amps == swapped_sv.amps);
    }

    #[test]
    fn new_state_vector() {
        let sv = StateVector::new(5);
        assert!(sv.amps[0] == Complex64::new(1.0, 0.0));
    }

    #[test]
    fn custom_state_vector() {
        let sv = StateVector::basis(5, 4);
        assert!(sv.amps[4] == Complex64::new(1.0, 0.0));
    }

    #[test]
    fn cnot() {
        let mut sv = StateVector::basis(5, 1);
        let controlled_not_sv = StateVector::basis(5, 3);
        sv.apply_1q(&[0], 1, Gate::X);
        assert!(sv.amps == controlled_not_sv.amps);
    }

    #[test]
    fn toffoli() {
        let mut sv = StateVector::new(3);
        sv.apply_1q(&[], 0, Gate::H);
        sv.apply_1q(&[0], 1, Gate::X);
        // Toffoli gate
        sv.apply_1q(&[0, 1], 2, Gate::X);

        let check_amps = vec![
            Complex64::new(FRAC_1_SQRT_2, 0.0),
            Complex64::new(0.0, 0.0),
            Complex64::new(0.0, 0.0),
            Complex64::new(0.0, 0.0),
            Complex64::new(0.0, 0.0),
            Complex64::new(0.0, 0.0),
            Complex64::new(0.0, 0.0),
            Complex64::new(FRAC_1_SQRT_2, 0.0),
        ];
        assert!(sv.amps == check_amps);
    }

    #[test]
    fn measure() {
        let mut sv = StateVector::new(2);
        sv.apply_1q(&[], 0, Gate::H);
        sv.apply_1q(&[], 1, Gate::H);
        let mut rng = ChaCha8Rng::seed_from_u64(40_317);
        let result = sv.measure(1, &mut rng);
        assert!(result);
    }
}
