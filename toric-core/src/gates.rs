use num_complex::Complex64;
use std::f64::consts::{FRAC_1_SQRT_2, PI};
use std::ops::Mul;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Gate {
    /// Hadamard gate
    H,
    /// 1qubit Identity gate
    I,
    /// 2qubit Identity gate
    I2,
    /// Rotation gate around x-axis
    RX(f64),
    /// Rotation gate around y-axis
    RY(f64),
    /// Rotation gate around z-axis
    RZ(f64),
    /// General phase gate
    P(f64),
    /// P(pi/2)
    S,
    /// Adjoint of S
    Sdg,
    /// P(pi/4)
    T,
    /// Adjoint of T
    Tdg,
    /// General unitary gate
    U(f64, f64, f64),
    /// Pauli X gate
    X,
    /// Square root of X gate
    Xsqr,
    /// Adjoint of Xsqr
    XsqrDg,
    /// Pauli Y gate
    Y,
    /// Pauli Z gate
    Z,
    /// Custom 1-qubit gate
    Matrix1([[Complex64; 2]; 2]),
    /// 2-qubit - SWAP gate
    Swap,
    /// 2-qubit ISWAP gate
    ISwap,
    /// Adjoint of 2-qubit ISWAP gate
    ISwapDg,
    /// Custom 2-qubit gate
    Matrix2([[Complex64; 4]; 4]),
}

impl Mul for Gate {
    type Output = Option<Self>;
    fn mul(self, g: Self) -> Self::Output {
        if self.arity() == g.arity() {
            match self.arity() {
                1 => {
                    let mut result = [[Complex64::new(0.0, 0.0); 2]; 2];
                    let m1 = self.matrix1().unwrap();
                    let m2 = g.matrix1().unwrap();
                    for (i, m1_row) in m1.iter().enumerate() {
                        for (j, m2_row) in m2.iter().enumerate() {
                            for (k, m2_elem) in m2_row.iter().enumerate() {
                                result[i][k] += m1_row[j] * *m2_elem;
                            }
                        }
                    }
                    Some(Gate::Matrix1(result))
                }
                2 => {
                    let mut result = [[Complex64::new(0.0, 0.0); 4]; 4];
                    let m1 = self.matrix2().unwrap();
                    let m2 = g.matrix2().unwrap();
                    for (i, m1_row) in m1.iter().enumerate() {
                        for (j, m2_row) in m2.iter().enumerate() {
                            for (k, m2_elem) in m2_row.iter().enumerate() {
                                result[i][k] += m1_row[j] * *m2_elem;
                            }
                        }
                    }
                    Some(Gate::Matrix2(result))
                }
                _ => {
                    unreachable!();
                }
            }
        } else {
            None
        }
    }
}

impl Gate {
    /// Returns arity of a gate.
    pub const fn arity(&self) -> u8 {
        match self {
            Self::H
            | Self::I
            | Self::S
            | Self::Sdg
            | Self::X
            | Self::Xsqr
            | Self::XsqrDg
            | Self::Y
            | Self::Z
            | Self::T
            | Self::Tdg
            | Self::U(_, _, _)
            | Self::RX(_)
            | Self::RY(_)
            | Self::RZ(_)
            | Self::P(_)
            | Self::Matrix1(_) => 1,
            Self::I2 | Self::Swap | Self::ISwap | Self::ISwapDg | Self::Matrix2(_) => 2,
        }
    }

    /// Returns the matrix representation of a 1-qubit gate.
    pub fn matrix1(&self) -> Option<[[Complex64; 2]; 2]> {
        match self {
            Self::H => Some([
                [
                    Complex64::new(FRAC_1_SQRT_2, 0.0),
                    Complex64::new(FRAC_1_SQRT_2, 0.0),
                ],
                [
                    Complex64::new(FRAC_1_SQRT_2, 0.0),
                    Complex64::new(-FRAC_1_SQRT_2, 0.0),
                ],
            ]),
            Self::I => Some([
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
                [Complex64::new(0.0, 0.0), Complex64::new(1.0, 0.0)],
            ]),
            Self::RX(theta) => {
                let (s, c) = (theta / 2.0).sin_cos();
                Some([
                    [Complex64::new(c, 0.0), Complex64::new(0.0, -s)],
                    [Complex64::new(0.0, -s), Complex64::new(c, 0.0)],
                ])
            }
            Self::RY(theta) => {
                let (s, c) = (theta / 2.0).sin_cos();
                Some([
                    [Complex64::new(c, 0.0), Complex64::new(-s, 0.0)],
                    [Complex64::new(s, 0.0), Complex64::new(c, 0.0)],
                ])
            }
            Self::RZ(theta) => Some([
                [
                    Complex64::new(0.0, -theta / 2.0).exp(),
                    Complex64::new(0.0, 0.0),
                ],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, theta / 2.0).exp(),
                ],
            ]),
            Self::P(phi) => Some([
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
                [Complex64::new(0.0, 0.0), Complex64::new(0.0, *phi).exp()],
            ]),
            Self::S => Some([
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
                [Complex64::new(0.0, 0.0), Complex64::new(0.0, 1.0)],
            ]),
            Self::Sdg => Some([
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
                [Complex64::new(0.0, 0.0), Complex64::new(0.0, -1.0)],
            ]),
            Self::T => Some([
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, PI / 4.0).exp(),
                ],
            ]),
            Self::Tdg => Some([
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, -PI / 4.0).exp(),
                ],
            ]),
            Self::U(theta, phi, lambda) => {
                let (s, c) = (theta / 2.0).sin_cos();
                Some([
                    [
                        Complex64::new(c, 0.0),
                        -s * Complex64::new(0.0, *lambda).exp(),
                    ],
                    [
                        s * Complex64::new(0.0, *phi).exp(),
                        c * Complex64::new(0.0, *phi + *lambda).exp(),
                    ],
                ])
            }
            Self::X => Some([
                [Complex64::new(0.0, 0.0), Complex64::new(1.0, 0.0)],
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
            ]),
            Self::Xsqr => Some([
                [
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
                    1.0 / 2.0 * Complex64::new(1.0, -1.0),
                ],
                [
                    1.0 / 2.0 * Complex64::new(1.0, -1.0),
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
                ],
            ]),
            Self::XsqrDg => Some([
                [
                    1.0 / 2.0 * Complex64::new(1.0, -1.0),
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
                ],
                [
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
                    1.0 / 2.0 * Complex64::new(1.0, -1.0),
                ],
            ]),
            Self::Y => Some([
                [Complex64::new(0.0, 0.0), Complex64::new(0.0, -1.0)],
                [Complex64::new(0.0, 1.0), Complex64::new(0.0, 0.0)],
            ]),
            Self::Z => Some([
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
                [Complex64::new(0.0, 0.0), Complex64::new(-1.0, 0.0)],
            ]),
            Self::Matrix1(m) => Some(*m),
            Self::I2 | Self::Swap | Self::ISwap | Self::ISwapDg | Self::Matrix2(_) => None,
        }
    }

    pub fn matrix2(&self) -> Option<[[Complex64; 4]; 4]> {
        match self {
            Self::H
            | Self::I
            | Self::RX(_)
            | Self::RY(_)
            | Self::RZ(_)
            | Self::P(_)
            | Self::S
            | Self::Sdg
            | Self::T
            | Self::Tdg
            | Self::U(_, _, _)
            | Self::X
            | Self::Xsqr
            | Self::XsqrDg
            | Self::Y
            | Self::Z
            | Self::Matrix1(_) => None,
            Self::I2 => Some([
                [
                    Complex64::new(1.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                ],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(1.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                ],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(1.0, 0.0),
                    Complex64::new(0.0, 0.0),
                ],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(1.0, 0.0),
                ],
            ]),
            Self::Swap => Some([
                [
                    Complex64::new(1.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                ],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(1.0, 0.0),
                    Complex64::new(0.0, 0.0),
                ],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(1.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                ],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(1.0, 0.0),
                ],
            ]),
            Self::ISwap => Some([
                [
                    Complex64::new(1.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                ],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 1.0),
                    Complex64::new(0.0, 0.0),
                ],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 1.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                ],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, 0.0),
                    Complex64::new(1.0, 0.0),
                ],
            ]),
            Self::ISwapDg => Some([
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
            ]),
            Self::Matrix2(m) => Some(*m),
        }
    }

    /// Returns the adjoint gate U†, as a `Gate` variant.
    pub fn adjoint(&self) -> Self {
        match *self {
            Self::H | Self::I | Self::I2 | Self::X | Self::Y | Self::Z => *self,
            Self::P(phi) => Self::P(-phi),
            Self::S => Self::Sdg,
            Self::Sdg => Self::S,
            Self::T => Self::Tdg,
            Self::Tdg => Self::T,
            Self::U(theta, phi, lambda) => Self::U(-theta, -lambda, -phi),
            Self::RX(theta) => Self::RX(-theta),
            Self::RY(theta) => Self::RY(-theta),
            Self::RZ(theta) => Self::RZ(-theta),
            Self::Xsqr => Self::XsqrDg,
            Self::XsqrDg => Self::Xsqr,
            Self::Matrix1(m) => Self::Matrix1([
                [m[0][0].conj(), m[1][0].conj()],
                [m[0][1].conj(), m[1][1].conj()],
            ]),
            Self::Swap => Self::Swap,
            Self::ISwap => Self::ISwapDg,
            Self::ISwapDg => Self::ISwap,
            Self::Matrix2(m) => Self::Matrix2([
                [
                    m[0][0].conj(),
                    m[1][0].conj(),
                    m[2][0].conj(),
                    m[3][0].conj(),
                ],
                [
                    m[0][1].conj(),
                    m[1][1].conj(),
                    m[2][1].conj(),
                    m[3][1].conj(),
                ],
                [
                    m[0][2].conj(),
                    m[1][2].conj(),
                    m[2][2].conj(),
                    m[3][2].conj(),
                ],
                [
                    m[0][3].conj(),
                    m[1][3].conj(),
                    m[2][3].conj(),
                    m[3][3].conj(),
                ],
            ]),
        }
    }

    /// Checks if gate is a clifford gate. Gates with angle parameter are never
    /// recognized as clifford gates. This might change in the future.
    pub fn is_clifford(&self) -> bool {
        match *self {
            Self::H
            | Self::I
            | Self::I2
            | Self::S
            | Self::Sdg
            | Self::X
            | Self::Xsqr
            | Self::XsqrDg
            | Self::Y
            | Self::Z
            | Self::Swap
            | Self::ISwap
            | Self::ISwapDg => true,
            Self::T
            | Self::Tdg
            | Self::U(_, _, _)
            | Self::RX(_)
            | Self::RY(_)
            | Self::RZ(_)
            | Self::P(_)
            | Self::Matrix1(_)
            | Self::Matrix2(_) => false,
        }
    }
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn unitary_i() {
        let res = (Gate::I * Gate::I.adjoint()).unwrap();
        debug_assert!(res.matrix1() == Gate::I.matrix1(), "{:?}", res.matrix1());
    }

    #[test]
    fn unitary_i2() {
        let res = (Gate::I2 * Gate::I2.adjoint()).unwrap();
        debug_assert!(res.matrix2() == Gate::I2.matrix2(), "{:?}", res.matrix2());
    }

    #[test]
    fn unitary_rx() {
        let res = (Gate::RX(100.0) * Gate::RX(100.0).adjoint()).unwrap();
        let res_matrix = res.matrix1().unwrap();
        let diff = (res_matrix[0][0] + res_matrix[1][1] - 2.0).norm();
        debug_assert!(diff < 1e-15, "{:?}", res_matrix);
    }

    #[test]
    fn unitary_ry() {
        let res = (Gate::RY(100.0) * Gate::RY(100.0).adjoint()).unwrap();
        let res_matrix = res.matrix1().unwrap();
        let diff = (res_matrix[0][0] + res_matrix[1][1] - 2.0).norm();
        debug_assert!(diff < 1e-15, "{:?}", res_matrix);
    }

    #[test]
    fn unitary_rz() {
        let res = (Gate::RZ(100.0) * Gate::RZ(100.0).adjoint()).unwrap();
        let res_matrix = res.matrix1().unwrap();
        let diff = (res_matrix[0][0] + res_matrix[1][1] - 2.0).norm();
        debug_assert!(diff < 1e-15, "{:?}", res_matrix);
    }

    #[test]
    fn unitary_p() {
        let res = (Gate::P(100.0) * Gate::P(100.0).adjoint()).unwrap();
        let res_matrix = res.matrix1().unwrap();
        let diff = (res_matrix[0][0] + res_matrix[1][1] - 2.0).norm();
        debug_assert!(diff < 1e-15, "{:?}", res_matrix);
    }

    #[test]
    fn unitary_s() {
        let res = (Gate::S * Gate::S.adjoint()).unwrap();
        debug_assert!(res.matrix1() == Gate::I.matrix1(), "{:?}", res.matrix1());
    }

    #[test]
    fn unitary_sdg() {
        let res = (Gate::Sdg * Gate::Sdg.adjoint()).unwrap();
        debug_assert!(res.matrix1() == Gate::I.matrix1(), "{:?}", res.matrix1());
    }

    #[test]
    fn unitary_t() {
        let res = (Gate::T * Gate::T.adjoint()).unwrap();
        debug_assert!(res.matrix1() == Gate::I.matrix1(), "{:?}", res.matrix1());
    }

    #[test]
    fn unitary_tdg() {
        let res = (Gate::Tdg * Gate::Tdg.adjoint()).unwrap();
        debug_assert!(res.matrix1() == Gate::I.matrix1(), "{:?}", res.matrix1());
    }

    #[test]
    fn unitary_u() {
        let res =
            (Gate::U(PI, PI / 2.0, PI / 2.0) * Gate::U(PI, PI / 2.0, PI / 2.0).adjoint()).unwrap();
        debug_assert!(res.matrix1() == Gate::I.matrix1(), "{:?}", res.matrix1());
    }

    #[test]
    fn unitary_x() {
        let res = (Gate::X * Gate::X.adjoint()).unwrap();
        debug_assert!(res.matrix1() == Gate::I.matrix1(), "{:?}", res.matrix1());
    }

    #[test]
    fn unitary_xsqr() {
        let res = (Gate::Xsqr * Gate::Xsqr.adjoint()).unwrap();
        debug_assert!(res.matrix1() == Gate::I.matrix1(), "{:?}", res.matrix1());
    }

    #[test]
    fn unitary_xsqrdg() {
        let res = (Gate::XsqrDg * Gate::XsqrDg.adjoint()).unwrap();
        debug_assert!(res.matrix1() == Gate::I.matrix1(), "{:?}", res.matrix1());
    }

    #[test]
    fn unitary_y() {
        let res = (Gate::Y * Gate::Y.adjoint()).unwrap();
        debug_assert!(res.matrix1() == Gate::I.matrix1(), "{:?}", res.matrix1());
    }

    #[test]
    fn unitary_z() {
        let res = (Gate::Z * Gate::Z.adjoint()).unwrap();
        debug_assert!(res.matrix1() == Gate::I.matrix1(), "{:?}", res.matrix1());
    }

    #[test]
    fn unitary_matrix1() {
        let m = [
            [Complex64::new(0.0, 1.0), Complex64::new(0.0, 0.0)],
            [Complex64::new(0.0, 0.0), Complex64::new(0.0, 1.0)],
        ];
        let res = (Gate::Matrix1(m) * Gate::Matrix1(m).adjoint()).unwrap();
        debug_assert!(res.matrix1() == Gate::I.matrix1(), "{:?}", res.matrix1());
    }

    #[test]
    fn unitary_swap() {
        let res = (Gate::Swap * Gate::Swap.adjoint()).unwrap();
        debug_assert!(res.matrix2() == Gate::I2.matrix2(), "{:?}", res.matrix2());
    }

    #[test]
    fn unitary_iswap() {
        let res = (Gate::ISwap * Gate::ISwap.adjoint()).unwrap();
        debug_assert!(res.matrix2() == Gate::I2.matrix2(), "{:?}", res.matrix2());
    }

    #[test]
    fn unitary_iswapdg() {
        let res = (Gate::ISwapDg * Gate::ISwapDg.adjoint()).unwrap();
        debug_assert!(res.matrix2() == Gate::I2.matrix2(), "{:?}", res.matrix2());
    }

    #[test]
    fn unitary_matrix2() {
        let iswap = [
            [
                Complex64::new(1.0, 0.0),
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, 0.0),
            ],
            [
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, 1.0),
                Complex64::new(0.0, 0.0),
            ],
            [
                Complex64::new(0.0, 0.0),
                Complex64::new(0.0, 1.0),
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
        let res = (Gate::Matrix2(iswap) * Gate::Matrix2(iswap).adjoint()).unwrap();
        debug_assert!(res.matrix2() == Gate::I2.matrix2(), "{:?}", res.matrix2());
    }
}
