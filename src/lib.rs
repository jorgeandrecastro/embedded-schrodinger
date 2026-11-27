
// Copyright (C) 2025 Jorge Andre Castro

#![no_std]
#![forbid(unsafe_code)]
#![doc = include_str!("../README.md")]

use embedded_f32_sqrt::sqrt;

/// Solver for the **one-dimensional time-independent Schrödinger equation**.
///
/// The solution uses the **shooting method** combined with a 30-iteration
/// binary search.
///
/// The implementation is entirely `no_std`, with no `libm` or C bindings.
/// All square-root operations are delegated to
/// [`embedded-f32-sqrt`](https://docs.rs/embedded-f32-sqrt), which uses
/// the Newton-Raphson algorithm on IEEE 754 `f32`.
///
/// # Const generic parameter
///
/// `N`: number of points in the spatial grid (must be ≥ 3).
///
/// # Example
///
/// ```rust
/// use embedded_schrodinger::SchrodingerSolver;
///
/// const N: usize = 100;
///
/// // Infinite potential well (V = 0 inside)
/// let potential = [0.0f32; N];
///
/// // Atomic units: ħ = 1, m = 1, dx = 0.01
/// let solver = SchrodingerSolver::new(potential, 0.01, 1.0, 1.0);
///
/// let mut psi = [0.0f32; N];
/// let energy = solver.find_eigenstate(0.1, 20.0, &mut psi)
///     .expect("No solution found in the given interval");
///
/// // In atomic units, E₁ ≈ π²/2 ≈ 4.935 for L = 1 (N·dx = 1.0)
/// assert!((energy - 4.935).abs() < 0.5);
/// ```
pub struct SchrodingerSolver<const N: usize> {
    /// Discrete potential values `V(xᵢ)` on the spatial grid.
    pub potential: [f32; N],
    /// Spatial step `dx` (in meters or reduced units, depending on the system).
    pub dx: f32,
    /// Reduced Planck constant `ħ` (in J·s or reduced units).
    pub hbar: f32,
    /// Particle mass `m` (in kg or reduced units).
    pub mass: f32,
}

impl<const N: usize> SchrodingerSolver<N> {
    /// Creates a new solver.
    ///
    /// # Arguments
    ///
    /// - `potential` — values of `V(xᵢ)` at the `N` grid points.
    /// - `dx`        — uniform spatial step.
    /// - `hbar`      — reduced Planck constant `ħ`.
    /// - `mass`      — particle mass.
    ///
    /// # Example
    ///
    /// ```rust
    /// use embedded_schrodinger::SchrodingerSolver;
    /// let solver = SchrodingerSolver::<64>::new([0.0f32; 64], 0.01, 1.0, 1.0);
    /// ```
    #[inline]
    pub fn new(potential: [f32; N], dx: f32, hbar: f32, mass: f32) -> Self {
        Self { potential, dx, hbar, mass }
    }

    /// Integrates the wavefunction from **left to right** for a given energy `energy`.
    ///
    /// Applies the recurrence relation obtained by discretizing the Schrödinger
    /// equation using **centered finite differences**:
    ///
    /// ```text
    /// ψᵢ₊₁ = 2ψᵢ − ψᵢ₋₁ − (2m·dx²/ħ²)(E − V(xᵢ))ψᵢ
    /// ```
    ///
    /// The initial boundary conditions are those of an **infinite well**:
    /// `ψ(0) = 0`, `ψ(1) = 0.001` (an arbitrary initial impulse).
    ///
    /// # Return value
    ///
    /// The value of `ψ` at the last grid point (`ψ[N-1]`).
    /// If propagation diverges (NaN or infinity), the last finite value is returned.
    pub fn integrate_wavefunction(&self, energy: f32, psi: &mut [f32; N]) -> f32 {
        psi[0] = 0.0;
        psi[1] = 0.001;

        // Kinetic factor: (2·m·dx²) / ħ²
        let k_factor = (2.0 * self.mass * self.dx * self.dx) / (self.hbar * self.hbar);

        for i in 1..(N - 1) {
            psi[i + 1] = 2.0 * psi[i]
                - psi[i - 1]
                - k_factor * (energy - self.potential[i]) * psi[i];

            // Prevent divergence from corrupting the calculation on an MCU.
            if psi[i + 1].is_infinite() || psi[i + 1].is_nan() {
                return psi[i];
            }
        }

        psi[N - 1]
    }

    /// Normalizes the wavefunction `ψ` according to `∫|ψ|² dx = 1`.
    ///
    /// Numerical integration uses the **rectangle method**.
    /// The square root is calculated using
    /// [`embedded_f32_sqrt::sqrt`] (Newton-Raphson, without `libm`).
    ///
    /// # Errors
    ///
    /// - `"Mathematical error while calculating the norm (NaN/Infinity)"` if
    ///   the sum produces a non-numeric value.
    /// - `"Cannot normalize a wavefunction with zero norm"` if the calculated
    ///   norm is zero.
    pub fn normalize(&self, psi: &mut [f32; N]) -> Result<(), &'static str> {
        let mut sum = 0.0f32;

        for &val in psi.iter() {
            sum += val * val * self.dx;
        }

        let norm = sqrt(sum)
            .map_err(|_| "Mathematical error while calculating the norm (NaN/Infinity)")?;

        if norm > 0.0 {
            for val in psi.iter_mut() {
                *val /= norm;
            }
            Ok(())
        } else {
            Err("Cannot normalize a wavefunction with zero norm")
        }
    }

    /// Finds an **eigenstate** (energy + wavefunction) using the **shooting method**.
    ///
    /// The algorithm performs a binary search over the interval `[e_min, e_max]`.
    /// At each iteration, it integrates `ψ` and examines the right boundary value
    /// to determine which side contains the sought eigenvalue.
    ///
    /// 30 iterations provide precision on the order of `2⁻³⁰` of the initial
    /// interval, corresponding to the machine precision of `f32`.
    ///
    /// # Arguments
    ///
    /// - `e_min` — lower bound of the search range (units consistent with `hbar`/`mass`).
    /// - `e_max` — upper bound of the search range.
    /// - `psi`   — mutable buffer in which the normalized wavefunction is written.
    ///
    /// # Return value
    ///
    /// - `Ok(energy)` — converged eigenenergy in the chosen unit.
    /// - `Err(msg)`   — if final normalization fails.
    ///
    /// # Example
    ///
    /// ```rust
    /// use embedded_schrodinger::SchrodingerSolver;
    ///
    /// const N: usize = 200;
    /// let solver = SchrodingerSolver::new([0.0f32; N], 0.005, 1.0, 1.0);
    /// let mut psi = [0.0f32; N];
    ///
    /// let e1 = solver.find_eigenstate(1.0, 10.0, &mut psi).unwrap();
    /// // In atomic units, E₁ ≈ π²/2 ≈ 4.935
    /// assert!((e1 - 4.935).abs() < 0.3);
    /// ```
    pub fn find_eigenstate(
        &self,
        mut e_min: f32,
        mut e_max: f32,
        psi: &mut [f32; N],
    ) -> Result<f32, &'static str> {
        let mut e_mid = 0.0f32;

        for _ in 0..30 {
            e_mid = 0.5 * (e_min + e_max);
            let psi_boundary = self.integrate_wavefunction(e_mid, psi);

            // Corrected bisection logic.
            // ψ_boundary > 0 means the energy is below the eigenvalue,
            // so increase e_min (rather than decreasing e_max).
            if psi_boundary > 0.0 {
                e_min = e_mid;
            } else {
                e_max = e_mid;
            }
        }

        self.normalize(psi)?;

        Ok(e_mid)
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Unit tests
// ─────────────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    /// In atomic units (ħ = 1, m = 1), the ground-state energy in an
    /// infinite well of width L is:
    ///   E₁ = π² / (2 L²)
    ///
    /// For L = 1.0 (N·dx = 1.0): E₁ ≈ 4.9348
    #[test]
    fn test_infinite_well_ground_state_energy() {
        const N: usize = 200;
        let dx = 1.0 / N as f32;
        let solver = SchrodingerSolver::new([0.0f32; N], dx, 1.0, 1.0);
        let mut psi = [0.0f32; N];

        let energy = solver
            .find_eigenstate(1.0, 15.0, &mut psi)
            .expect("find_eigenstate failed");

        // Analytical reference: π²/2 ≈ 4.9348
        let e_ref = core::f32::consts::PI * core::f32::consts::PI / 2.0;
        assert!(
            (energy - e_ref).abs() < 0.5,
            "Ground-state energy out of tolerance: {energy} vs {e_ref}"
        );
    }

    /// The normalized wavefunction's norm should equal 1
    /// (to the numerical precision of rectangle-rule integration).
    #[test]
    fn test_normalization_unit_norm() {
        const N: usize = 200;
        let dx = 1.0 / N as f32;
        let solver = SchrodingerSolver::new([0.0f32; N], dx, 1.0, 1.0);
        let mut psi = [0.0f32; N];

        solver
            .find_eigenstate(1.0, 15.0, &mut psi)
            .expect("find_eigenstate failed");

        let norm_sq: f32 = psi.iter().map(|&v| v * v * dx).sum();
        assert!(
            (norm_sq - 1.0).abs() < 1e-3,
            "Squared norm should be ≈ 1, got: {norm_sq}"
        );
    }

    /// A nonzero constant potential shifts the eigenenergy.
    /// For V₀ = 1.0, E₁_shifted ≈ E₁_free + V₀.
    #[test]
    fn test_constant_potential_energy_shift() {
        const N: usize = 200;
        let dx = 1.0 / N as f32;

        let solver_libre = SchrodingerSolver::new([0.0f32; N], dx, 1.0, 1.0);
        let solver_offset = SchrodingerSolver::new([1.0f32; N], dx, 1.0, 1.0);

        let mut psi = [0.0f32; N];

        let e_libre = solver_libre
            .find_eigenstate(1.0, 15.0, &mut psi)
            .expect("Free solver failed");

        let e_offset = solver_offset
            .find_eigenstate(2.0, 16.0, &mut psi)
            .expect("Offset solver failed");

        assert!(
            (e_offset - e_libre - 1.0).abs() < 0.5,
            "Incorrect energy shift: {e_offset} - {e_libre} ≠ 1.0"
        );
    }

    /// Checks that normalization returns an error for an all-zero array.
    #[test]
    fn test_normalization_returns_error_for_zero_vector() {
        const N: usize = 50;
        let solver = SchrodingerSolver::new([0.0f32; N], 0.01, 1.0, 1.0);
        let mut psi = [0.0f32; N];

        let result = solver.normalize(&mut psi);
        assert!(result.is_err(), "Should fail for a zero wavefunction");
    }

    /// Checks that `integrate_wavefunction` returns a finite value
    /// for a physically reasonable energy.
    #[test]
    fn test_integration_produces_finite_value() {
        const N: usize = 100;
        let dx = 0.01;
        let solver = SchrodingerSolver::new([0.0f32; N], dx, 1.0, 1.0);
        let mut psi = [0.0f32; N];

        let boundary = solver.integrate_wavefunction(5.0, &mut psi);
        assert!(
            boundary.is_finite(),
            "Boundary value should be finite, got: {boundary}"
        );
    }
}