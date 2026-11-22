use num_complex::Complex64;
use std::f64::consts::{FRAC_1_SQRT_2, PI};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Gate {
    /// Hadamard gate
    H,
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

impl Gate {
    /// Returns arity of a gate.
    pub const fn arity(&self) -> u8 {
        match self {
            Self::H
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
            Self::Swap | Self::ISwap | Self::ISwapDg | Self::Matrix2(_) => 2,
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
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
                ],
                [
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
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
            Self::Swap | Self::ISwap | Self::ISwapDg | Self::Matrix2(_) => None,
        }
    }

    pub fn matrix2(&self) -> Option<[[Complex64; 4]; 4]> {
        match self {
            Self::H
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
            Self::H | Self::X | Self::Y | Self::Z => *self,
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
            | Self::Matrix1(_) => false,
            Self::Matrix2(_) => false,
        }
    }
}
