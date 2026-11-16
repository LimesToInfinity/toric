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
    Xsqrdg,
    /// Pauli Y gate
    Y,
    /// Pauli Z gate
    Z,
    /// Custom gate
    Matrix([[Complex64; 2]; 2]),
}

impl Gate {
    pub fn create_gate(&self) -> [[Complex64; 2]; 2] {
        match self {
            Self::H => [
                [
                    Complex64::new(FRAC_1_SQRT_2, 0.0),
                    Complex64::new(FRAC_1_SQRT_2, 0.0),
                ],
                [
                    Complex64::new(FRAC_1_SQRT_2, 0.0),
                    Complex64::new(-FRAC_1_SQRT_2, 0.0),
                ],
            ],
            Self::RX(theta) => {
                let (s, c) = (theta / 2.0).sin_cos();
                [
                    [Complex64::new(c, 0.0), Complex64::new(0.0, -s)],
                    [Complex64::new(0.0, -s), Complex64::new(c, 0.0)],
                ]
            }
            Self::RY(theta) => {
                let (s, c) = (theta / 2.0).sin_cos();
                [
                    [Complex64::new(c, 0.0), Complex64::new(-s, 0.0)],
                    [Complex64::new(s, 0.0), Complex64::new(c, 0.0)],
                ]
            }
            Self::RZ(theta) => [
                [
                    Complex64::new(0.0, -theta / 2.0).exp(),
                    Complex64::new(0.0, 0.0),
                ],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, theta / 2.0).exp(),
                ],
            ],
            Self::P(phi) => [
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
                [Complex64::new(0.0, 0.0), Complex64::new(0.0, *phi).exp()],
            ],
            Self::S => [
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
                [Complex64::new(0.0, 0.0), Complex64::new(0.0, 1.0)],
            ],
            Self::Sdg => [
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
                [Complex64::new(0.0, 0.0), Complex64::new(0.0, -1.0)],
            ],
            Self::T => [
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, PI / 4.0).exp(),
                ],
            ],
            Self::Tdg => [
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
                [
                    Complex64::new(0.0, 0.0),
                    Complex64::new(0.0, -PI / 4.0).exp(),
                ],
            ],
            Self::U(theta, phi, lambda) => {
                let (s, c) = (theta / 2.0).sin_cos();
                [
                    [
                        Complex64::new(c, 0.0),
                        -s * Complex64::new(0.0, *lambda).exp(),
                    ],
                    [
                        s * Complex64::new(0.0, *phi).exp(),
                        c * Complex64::new(0.0, *phi + *lambda).exp(),
                    ],
                ]
            }
            Self::X => [
                [Complex64::new(0.0, 0.0), Complex64::new(1.0, 0.0)],
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
            ],
            Self::Xsqr => [
                [
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
                    1.0 / 2.0 * Complex64::new(1.0, -1.0),
                ],
                [
                    1.0 / 2.0 * Complex64::new(1.0, -1.0),
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
                ],
            ],
            Self::Xsqrdg => [
                [
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
                ],
                [
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
                    1.0 / 2.0 * Complex64::new(1.0, 1.0),
                ],
            ],
            Self::Y => [
                [Complex64::new(0.0, 0.0), Complex64::new(0.0, -1.0)],
                [Complex64::new(0.0, 1.0), Complex64::new(0.0, 0.0)],
            ],
            Self::Z => [
                [Complex64::new(1.0, 0.0), Complex64::new(0.0, 0.0)],
                [Complex64::new(0.0, 0.0), Complex64::new(-1.0, 0.0)],
            ],
            Self::Matrix(m) => *m,
        }
    }

    /// Returns the adjoint gate U†, as a gate.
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
            Self::Xsqr => Self::Xsqrdg,
            Self::Xsqrdg => Self::Xsqr,
            Self::Matrix(m) => Self::Matrix([
                [m[0][0].conj(), m[1][0].conj()],
                [m[0][1].conj(), m[1][1].conj()],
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
            | Self::Xsqrdg
            | Self::Y
            | Self::Z => true,
            Self::T
            | Self::Tdg
            | Self::U(_, _, _)
            | Self::RX(_)
            | Self::RY(_)
            | Self::RZ(_)
            | Self::P(_)
            | Self::Matrix(_) => false,
        }
    }
}
