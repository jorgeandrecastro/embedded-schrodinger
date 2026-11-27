# embedded-schrodinger

[![no_std](https://img.shields.io/badge/no__std-✓-green)](https://docs.rust-embedded.org/book/intro/no-std.html)
[![no libm](https://img.shields.io/badge/libm-✗-red)](https://crates.io/crates/libm)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/License-MIT%20or%20Apache--2.0-blue.svg)](https://opensource.org/licenses/MIT)
[![docs.rs](https://docs.rs/rp2350-linker/badge.svg)](https://docs.rs/rp2350-linker)
A solver for the **one-dimensional time-independent Schrödinger equation**,
designed for **embedded systems** (`no_std`, no `libm`, no C bindings,
and no `unsafe`).

---

## Numerical method

The solver uses the **shooting method**:

1. For a candidate energy `E`, the wavefunction `ψ` is propagated from left
   to right using the **centered finite-difference** recurrence relation:
```text
   ψᵢ₊₁ = 2ψᵢ − ψᵢ₋₁ − (2m·dx²/ħ²)(E − V(xᵢ))ψᵢ
```
2. A **binary search** (30 iterations) adjusts `E` until `ψ(xₙ) ≈ 0`
   (the infinite-well boundary condition).
   The sign convention is:
   - `ψ(xₙ) > 0` → `E` is too low → increase `e_min`
   - `ψ(xₙ) < 0` → `E` is too high → decrease `e_max`
3. The converged wavefunction is **normalized**: `∫|ψ|² dx = 1`.

---

## Features

| Property          | Value                                          |
|-------------------|------------------------------------------------|
| `no_std`          | ✅ yes                                         |
| `libm`            | ❌ not used                                    |
| C bindings        | ❌ none                                        |
| `unsafe`          | ❌ `#![forbid(unsafe_code)]`                   |
| Square root       | Newton-Raphson via `embedded-f32-sqrt`         |
| Precision         | `f32` (IEEE 754 single precision)              |
| Validated targets | Cortex-M33, Cortex-M4F, and host               |

---

## Install

In your `Cargo.toml`:

```toml
[dependencies]
embedded-schrodinger = "0.2"
```

---

## Quick example

```rust
use embedded_schrodinger::SchrodingerSolver;

const N: usize = 200;

// Infinite potential well (V = 0 inside)
let potential = [0.0f32; N];

// Atomic units: ħ = 1, m = 1, dx = L/N with L = 1
let solver = SchrodingerSolver::new(potential, 1.0 / N as f32, 1.0, 1.0);

let mut psi = [0.0f32; N];
let energy = solver
    .find_eigenstate(1.0, 15.0, &mut psi)
    .expect("No solution found in the given interval");

// E₁ = π²/2 ≈ 4.935 in atomic units for L = 1
println!("Ground-state energy: {:.4}", energy);
```

---

## Dependencies

| Crate               | Purpose                                      |
|---------------------|----------------------------------------------|
| `embedded-f32-sqrt` | `f32` Newton-Raphson square root, `no_std`   |

No other dependencies. No operating system access.

---

## 🛡️ License

Licensed under either of:

    MIT license (http://opensource.org/licenses/MIT)

    Apache License, Version 2.0 (http://www.apache.org/licenses/LICENSE-2.0)

at your option.

## 🦅 About

Developed by Jorge Andre Castro.