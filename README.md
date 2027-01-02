# Peroxide

[![On crates.io](https://img.shields.io/crates/v/peroxide.svg)](https://crates.io/crates/peroxide)
[![On docs.rs](https://docs.rs/peroxide/badge.svg)](https://docs.rs/peroxide)
[![JOSS](https://joss.theoj.org/papers/10.21105/joss.10366/status.svg)](https://doi.org/10.21105/joss.10366)
[![DOI](https://zenodo.org/badge/130400565.svg)](https://zenodo.org/doi/10.5281/zenodo.10815823)
![github](https://github.com/Axect/Peroxide/workflows/Github/badge.svg)

![maintenance](https://img.shields.io/badge/maintenance-actively--developed-brightgreen.svg)

Rust numeric library contains linear algebra, numerical analysis, statistics and machine learning tools with R, MATLAB, Python like macros.

## Quickstart

```bash
cargo add peroxide   # default profile is pure Rust, no system libraries needed
```

```rust
#[macro_use]
extern crate peroxide;
use peroxide::fuga::*;

fn main() {
    // R / MATLAB-style matrix literals
    let a = ml_matrix("1 2; 3 4");
    let b = c!(5, 6);

    // matrix-vector product (BLAS-dispatched when an `O3-*` feature is on)
    let c = &a * &b;

    a.print(); // pretty-formatted matrix
    c.print(); // [17, 39]
    a.det().print(); // -2
    a.inv().print();
}
```

For accelerated linear algebra, plotting, or DataFrame I/O, enable the matching feature flag (see [Install](#install) and [Available features](#available-features)).

## Table of Contents

- [Peroxide](#peroxide)
  - [Table of Contents](#table-of-contents)
  - [Why Peroxide?](#why-peroxide)
    - [1. Customize features](#1-customize-features)
    - [2. Easy to optimize](#2-easy-to-optimize)
    - [3. Friendly syntax](#3-friendly-syntax)
    - [4. Can choose two different coding styles.](#4-can-choose-two-different-coding-styles)
    - [5. Batteries included](#5-batteries-included)
    - [6. Compatible with Mathematics](#6-compatible-with-mathematics)
    - [7. Written in Rust](#7-written-in-rust)
  - [Pre-requisite](#pre-requisite)
  - [Install](#install)
    - [Most common combinations](#most-common-combinations)
    - [Available features](#available-features)
  - [Examples](#examples)
  - [Release notes](#release-notes)
  - [Contributing](#contributing)
  - [License](#license)
  - [Cite Peroxide](#cite-peroxide)

## Why Peroxide?

### 1. Customize features

Peroxide provides various features.

- `default` - Pure Rust (No dependencies of architecture - Perfect cross compilation)
- `O3-openblas` / `O3-openblas-system` / `O3-accelerate` / `O3-mkl` / `O3-netlib` - BLAS & LAPACK accelerated linear algebra; pick one backend flag (see [Pre-requisite](#pre-requisite))
- `plot` - With matplotlib of python, we can draw any plots.
- `complex` - Complex vectors, matrices, integration and 1D/2D Fourier transforms
- `rustfft` - Use RustFFT instead of the built-in FFT (enables `complex`)
- `parallel` - With some parallel functions
- `nc-native` - Pure Rust NetCDF Classic (CDF-1/2); `nc` adds system NetCDF-C and NetCDF-4
- `csv`, `json`, `arrow-ipc`, `parquet-lite`, `parquet` - Tabular file formats
- `npy`, `npz`, `fits`, `hdf5` - Scientific arrays and tables
- `serde` - serialization with [Serde](https://serde.rs/).
- `rkyv` - serialization with [rkyv](https://rkyv.org).

If you want to do high performance computation and more linear algebra, then choose one of the `O3-*` backend features.
If you don't want to depend C/C++ or Fortran libraries, then choose `default` feature.
If you want to draw plot with some great templates, then choose `plot` feature.

You can choose any features simultaneously.

### 2. Easy to optimize

Peroxide uses a 1D data structure to represent matrices, making it straightforward to integrate with BLAS (Basic Linear Algebra Subprograms).
This means that Peroxide can guarantee excellent performance for linear algebraic computations by leveraging the optimized routines provided by BLAS.

### 3. Friendly syntax

For users familiar with numerical computing libraries like NumPy, MATLAB, or R, Rust's syntax might seem unfamiliar at first.
This can make it more challenging to learn and use Rust libraries that heavily rely on Rust's unique features and syntax.

However, Peroxide aims to bridge this gap by providing a syntax that resembles the style of popular numerical computing environments.
With Peroxide, you can perform complex computations using a syntax similar to that of R, NumPy, or MATLAB, making it easier for users from these backgrounds to adapt to Rust and take advantage of its performance benefits.

For example,

```rust
#[macro_use]
extern crate peroxide;
use peroxide::prelude::*;

fn main() {
    // MATLAB like matrix constructor
    let a = ml_matrix("1 2;3 4");

    // R like matrix constructor (default)
    let b = matrix(c!(1,2,3,4), 2, 2, Row);

    // Or use zeros
    let mut z = zeros(2, 2);
    z[(0,0)] = 1.0;
    z[(0,1)] = 2.0;
    z[(1,0)] = 3.0;
    z[(1,1)] = 4.0;

    // Simple but effective operations
    let c = a * b; // Matrix multiplication (BLAS integrated)

    // Easy to pretty print
    c.print();
    //       c[0] c[1]
    // r[0]    7   10
    // r[1]   15   22

    // Easy to do linear algebra
    c.det().print();
    c.inv().print();

    // and etc.
}
```

### 4. Can choose two different coding styles.

In peroxide, there are two different options.

- `prelude`: To simple use.
- `fuga`: To choose numerical algorithms explicitly.

For examples, let's see norm.

In `prelude`, use `norm` is simple: `a.norm()`. But it only uses L2 norm for `Vec<f64>`. (For `Matrix`, Frobenius norm.)
```rust
#[macro_use]
extern crate peroxide;
use peroxide::prelude::*;

fn main() {
    let a = c!(1, 2, 3);
    let l2 = a.norm();      // L2 is default vector norm

    assert_eq!(l2, 14f64.sqrt());
}
```

In `fuga`, use various norms. But you should write a little bit longer than `prelude`.
```rust
#[macro_use]
extern crate peroxide;
use peroxide::fuga::*;

fn main() {
    let a = c!(1, 2, 3);
    let l1 = a.norm(Norm::L1);
    let l2 = a.norm(Norm::L2);
    let l_inf = a.norm(Norm::LInf);
    assert_eq!(l1, 6f64);
    assert_eq!(l2, 14f64.sqrt());
    assert_eq!(l_inf, 3f64);
}
```

### 5. Batteries included

Peroxide can do many things. 

- Linear Algebra: effective `Matrix` structure, LU / QR / SVD / Cholesky decompositions (`O3` feature for the last one), determinant, inverse, block partitioning, reduced row echelon form, eigenvalue & eigenvector, matrix exponential
- Functional Programming: easier functional programming with `Vec<f64>`; matrix maps (`fmap`, `col_map`, `row_map`)
- Automatic Differentiation: const-generic `Jet<N>` for arbitrary-order forward AD (`Dual`, `HyperDual` aliases), `#[ad_function]` proc macro, exact Jacobian via `jacobian()`, Hessian via `hessian()`, `Real` trait over `f64` and `Jet<N>`
  - For nonempty inputs, `jacobian` evaluates the function once per input coordinate. An empty input needs one call to determine the output dimension. The output length must be fixed.
- Numerical Analysis
  - Signal processing: `conv` and `conv2` compute real linear convolution. `ConvMode::Full` keeps all samples, `Same` centers the result on the first input (left center for even kernels), and `Valid` keeps only complete overlaps.
  - With `complex`, `fft` accepts real or complex samples and `fft2` accepts a `ComplexMatrix`. The forward transform uses a negative exponent; `ifft` and `ifft2` divide by the number of samples. The native backend supports arbitrary lengths via radix-2 FFT and Bluestein's algorithm.
  - Large dense 1D and 2D real convolutions and polynomial products can use FFTs even without optional features. The two real inputs share a forward transform. Expect floating-point roundoff, especially near cancellation. Small kernels, narrow output windows and numerically sensitive inputs may use direct summation.
  - Repeated transforms on the same thread reuse the two most recent eligible FFT plans (axis length up to 16,384). This retains plan and scratch memory, not transform results.
  - Interpolation & splines: Lagrange interpolation, Cubic / Cubic Hermite (Akima, quadratic slope estimation) / B-Spline
    - Cubic and cubic Hermite splines require at least three finite, strictly increasing node coordinates with matching values. Reversing the integration limits reverses the sign. B-splines use the left limit at the final parameter.
  - Non-linear regression: Gradient Descent, Levenberg-Marquardt
    - A trial is invalid if its parameters or residuals are nonfinite or the model returns `None`. Gradient descent stops at the last accepted parameters. Levenberg-Marquardt retains those parameters and increases damping for another trial when the iteration and damping limits permit.
    - `get_error()` reports the root mean square residual at the returned parameters. It recomputes the RMSE with scaled residuals when the direct mean square overflows or falls below the normal floating-point range.
  - ODE (trait-based since `v0.36.0`): explicit (Ralston 3rd & 4th, Runge-Kutta 4th & 5th), embedded (Bogacki-Shampine 3(2), Runge-Kutta-Fehlberg 5(4) & 8(7), Dormand-Prince 5(4), Tsitouras 5(4)), implicit (Gauss-Legendre 4th)
    - `BasicODESolver::solve` advances by the accepted step and clips the final trial to the endpoint. For manual integration, `step_with_size` returns `(accepted_dt, next_dt)` and `stepper` reuses scratch space across calls.
    - With a deterministic, side-effect-free RHS, `solve_with_fsal` reuses derivatives in RK5, BS23, DP45 and TSIT45. Ordinary `solve` keeps every RHS call, including retries.
  - Numerical integration: Newton-Cotes, Gauss-Legendre (up to 30th order), adaptive Gauss-Kronrod (G7K15 through G30K61, absolute & relative tolerance variants, infinite intervals), QAGS for integrable singularities
    - `integrate` skips the integrand on zero-width intervals. On finite, nonempty intervals, `NewtonCotes(1)` through `NewtonCotes(10)` use precomputed weights for `f64` and `C64`. `gauss_kronrod_quadrature` reuses each shared node evaluation between the Gauss and Kronrod estimates on a panel.
  - Root finding (trait-based since `v0.37.0`): Bisection, False Position, Secant, Newton, Broyden
    - Newton and secant check the final iterate. Broyden's `tol` controls the residual. Its `rtol` is an absolute step threshold: a small step without convergence returns `NotConverge`, not a root.
- Statistics: probability distributions (Bernoulli, Uniform, Binomial, Normal, Gamma, Beta, Student's-t, LogNormal, Weighted Uniform), RNG algorithms (Acceptance-Rejection, Marsaglia Polar, Ziggurat, Piecewise Rejection Sampling), ordered statistics (median, R-compatible quantile), confusion matrix & metrics
  - Sample means for real vectors and matrix columns use compensated summation. Sample standard deviations can remain finite even when the variance overflows. With `parallel`, large covariance and correlation matrices can use multiple threads.
  - `OrderedStat::quantile` and `quantiles` support all nine R quantile types. Use `Type7` for R's default. Empty samples or samples containing `NaN` produce `NaN` results. A `NaN` probability produces `NaN` at that position. Probabilities outside `[0, 1]` by more than `100 * f64::EPSILON` panic.
  - `lm` fits an intercept and one or more targets. For rank-deficient designs it uses a numerical rank cutoff and includes the intercept in the minimum-norm calculation.
  - Bernoulli sampling never succeeds at probability zero. Piecewise rejection sampling rejects points with zero target density even on a zero draw. Seeded results can differ at exact ties and shared interval boundaries.
- Special functions: native Gamma, log-Gamma and Beta functions, plus functions from the pure-Rust `puruspe` crate. `ln_gamma(x)` returns the logarithm of the absolute value of Gamma. `phi(x)` uses the complementary error function to preserve small lower-tail probabilities.
- Utils: R / MATLAB / NumPy / Julia style macros & functions
- Plotting: matplotlib-based `Plot2D` via `pyo3` (`plot` feature)
- DataFrame: nullable typed columns, sorting, grouping, joins, reshaping, rolling statistics, matrix conversion and [scientific file formats](#dataframe-io).
  - Build a column with `Series::new` or `Series::from_options`, not a struct literal. The private bitmap is allocated only when a value is missing. `NaN` is a present value. Use `get` and `to_options` on nullable columns. Raw typed slices and `to_vec` require a dense column. Do not resize `Series::values` directly.
  - `validate()` checks names, dtypes, bitmap lengths and equal row counts. Use `pad_nulls()` or `truncate_to_shortest()` to align ragged columns explicitly before relational operations.
  - `sort_by("x", false)` is stable and ascending. Nulls sort last in both directions. Grouping treats null keys as equal; equality joins never match null keys. Both treat signed zeros as equal and group NaNs together.
  - `group_by(&["model"])?.agg(&[Agg::Mean("loss"), Agg::Std("loss")])?` returns groups in first-seen order. `describe_with`, `pivot_table`, `melt`, `asof_join`, `rolling_mean` and `to_matrix` cover common analysis steps. `sample`, `shuffle` and `train_test_split` require `rand`.

### 6. Compatible with Mathematics

After `0.23.0`, peroxide is compatible with mathematical structures.
`Matrix`, `Vec<f64>`, `f64` are considered as inner product vector spaces.
And `Matrix`, `Vec<f64>` are linear operators - `Vec<f64>` to `Vec<f64>` and `Vec<f64>` to `f64`.
For future, peroxide will include more & more mathematical concepts. (But still practical.)

### 7. Written in Rust

Rust provides a strong type system, ownership concepts, borrowing rules, and other features that enable developers to write safe and efficient code. It also offers modern programming techniques like trait-based abstraction and convenient error handling. Peroxide is developed to take full advantage of these strengths of Rust.

The example code demonstrates how Peroxide can be used to simulate the Lorenz attractor and visualize the results. It showcases some of the powerful features provided by Rust, such as the `?` operator for streamlined error handling and the `ODEProblem` trait for abstracting ODE problems.

Enable the [`plot` feature](#plot--pyo3-python-3--matplotlib) with `cargo add peroxide --features plot`. This example's `PlotStyle::Nature` requires SciencePlots (`pip install scienceplots`) and a working LaTeX installation with `dvipng` for the PNG output.

```rust
use peroxide::fuga::*;

fn main() -> Result<(), Box<dyn Error>> {
    let initial_conditions = vec![10f64, 1f64, 1f64];
    let rkf45 = RKF45::new(1e-4, 0.9, 1e-6, 1e-2, 100);
    let basic_ode_solver = BasicODESolver::new(rkf45);
    let (_, y_vec) = basic_ode_solver.solve(
        &Lorenz,
        (0f64, 100f64),
        1e-2,
        &initial_conditions,
    )?; // Error handling with `?` - can check constraint violation and etc.
    let y_mat = py_matrix(y_vec);
    let y0 = y_mat.col(0);
    let y2 = y_mat.col(2);

    // Simple but effective plotting
    let mut plt = Plot2D::new();
    plt
        .set_domain(y0)
        .insert_image(y2)
        .set_xlabel(r"$y_0$")
        .set_ylabel(r"$y_2$")
        .set_style(PlotStyle::Nature)
        .tight_layout()
        .set_dpi(600)
        .set_path("lorenz_rkf45.png")
        .savefig()?;

    Ok(())
}

struct Lorenz;

impl ODEProblem for Lorenz {
    fn rhs(&self, _t: f64, y: &[f64], dy: &mut [f64]) -> anyhow::Result<()> {
        dy[0] = 10f64 * (y[1] - y[0]);
        dy[1] = 28f64 * y[0] - y[1] - y[0] * y[2];
        dy[2] = -8f64 / 3f64 * y[2] + y[0] * y[1];
        Ok(())
    }
}
```

Running the code writes `lorenz_rkf45.png` to the current directory:

![Lorenz attractor](https://raw.githubusercontent.com/Axect/Peroxide/3638ecf3ae2c853992e88001d56d4e64deaddc8d/example_data/lorenz_rkf45.png)

Peroxide strives to leverage the benefits of the Rust language while providing a user-friendly interface for numerical computing and scientific simulations.

## Pre-requisite

Most features are pure Rust and require no system setup.
The three groups below depend on external libraries or runtimes; install the relevant prerequisites before enabling the corresponding feature flag.

### `O3`: BLAS + LAPACK

`O3` enables hardware-accelerated linear algebra (LU, QR, SVD, Cholesky, GEMV/GEMM dispatch) through the [`blas`](https://crates.io/crates/blas) and [`lapack`](https://crates.io/crates/lapack) FFI crates.
Those crates only provide function signatures, so the link backend that supplies the actual `dgemv_` / `dpotrf_` / ... symbols must be selected separately.
The simplest path is to enable one of the convenience flags below; each pulls in [`blas-src`](https://crates.io/crates/blas-src) and [`lapack-src`](https://crates.io/crates/lapack-src) with the matching backend.

| Convenience flag     | Backend                       | Build-time requirements                          |
| -------------------- | ----------------------------- | ------------------------------------------------ |
| `O3-openblas`        | OpenBLAS, compiled from source | C + Fortran toolchain, `make`, network access    |
| `O3-openblas-system` | System-installed OpenBLAS      | `pkg-config` + the OpenBLAS system package       |
| `O3-accelerate`      | Apple Accelerate               | macOS only (no extra system install)             |
| `O3-mkl`             | Intel MKL                      | Intel's redistributable (fetched automatically)  |
| `O3-netlib`          | Netlib reference, compiled from source | `cmake` + Fortran toolchain (lowest performance) |

By default, `O3-openblas` uses [`openblas-src`](https://crates.io/crates/openblas-src) to download and compile OpenBLAS during the Cargo build. This requires `gcc`, `gfortran`, `make`, and network access, but no BLAS system package. Another dependency enabling `openblas-src/system` can change this behavior.
The download happens over HTTPS through `openblas-src`'s default `rustls` TLS backend; if you depend on `openblas-src` directly with `default-features = false` (as some older guides suggest), you must re-enable one of its `rustls` / `native-tls` features yourself or the build will fail.

`openblas-src` also reads `OPENBLAS_NUM_THREADS` at build time. With OpenBLAS 0.3.32, setting it to `1` produces a single-threaded build, as can detecting only one core. Without locking, concurrent calls can silently return wrong results.

With `O3-openblas` alone, Peroxide serializes its matrix-vector, matrix-matrix and LAPACK calls for single-threaded and OpenMP builds. This does not disable parallelism within an OpenMP call or protect calls outside Peroxide. Bare `O3` and `O3-openblas-system` do not provide this protection.

For concurrent calls outside this protection, use a pthread build or set `OPENBLAS_USE_LOCKING=1` when building single-threaded OpenBLAS with `openblas-src`. For OpenMP, follow OpenBLAS's limits on concurrent calls. Rebuild from a clean directory after changing build settings. With the default `openblas-src` configuration, run `cargo clean -p openblas-src` (add `--release` for release builds) before rebuilding to avoid reusing the old library.

`O3-openblas-system` skips the source build and links the OpenBLAS already installed on the host, discovered via `pkg-config`:

| Platform              | Install                                              |
| --------------------- | ---------------------------------------------------- |
| Debian / Ubuntu       | `sudo apt install libopenblas-dev`                   |
| Fedora / RHEL         | `sudo dnf install openblas-devel`                    |
| Arch Linux            | `sudo pacman -S openblas`                            |
| macOS (Homebrew)      | `brew install openblas`                              |

If you need a backend not in the list above (for example BLIS or R's BLAS), enable the bare `O3` flag and add `blas-src` / `lapack-src` to your downstream binary's `Cargo.toml` with the appropriate features yourself.

> **Note:** `O3-accelerate` only builds on Apple targets. Enabling it on Linux or Windows fails while compiling `accelerate-src` with ``error: library kind `framework` is only supported on Apple targets``; pick `O3-openblas`, `O3-mkl`, or `O3-netlib` instead. For the same reason, exclude `O3-accelerate` (and `O3-mkl` / `O3-netlib` unless their toolchains are installed) when running tools like `cargo hack --each-feature` on Linux.

### `plot` / `pyo3`: Python 3 + matplotlib

`plot` enables the high-level `Plot2D` API, which renders figures by delegating to matplotlib through [`pyo3`](https://crates.io/crates/pyo3).
Python 3 with development headers is required at build time, and matplotlib is required at runtime.

| Step                                       | Command                                            |
| ------------------------------------------ | -------------------------------------------------- |
| Install Python 3 + dev headers (Debian)    | `sudo apt install python3 python3-dev`             |
| Install Python 3 + dev headers (Fedora)    | `sudo dnf install python3 python3-devel`           |
| Install matplotlib                         | `pip install matplotlib`                           |
| Science, Nature and IEEE styles            | `pip install scienceplots` and a working LaTeX installation |

If you use a virtual environment, activate it before building so that `pyo3` resolves to the intended interpreter (e.g. `source .venv/bin/activate`).
The plain `pyo3` flag enables the Python interop layer without pulling in the `Plot2D` API.

### DataFrame I/O

The default build needs no external C libraries. Each format is opt-in. The following limits matter when exchanging data with other programs.

| Feature | API and representation |
| --- | --- |
| `csv` | `read_csv` returns string columns. Empty fields (even quoted) and absent trailing fields now become null instead of shifting later rows. Extra fields are errors. |
| `json` | `read_json` accepts records or columns. `write_json_as` supports `JsonLayout::Rows` and `Columns`. `read_jsonl` and `write_jsonl` use one object per line. Use `read_json_with_schema` or `read_jsonl_with_schema` to override inference. Nested cells and nonfinite numbers are unsupported. |
| `arrow-ipc` | Uncompressed Feather V2 files and IPC streams. `read_ipc`, `write_ipc`, `read_ipc_stream`, `write_ipc_stream`. |
| `parquet-lite`, `parquet` | Flat tables. Lite supports uncompressed and Snappy, full adds the other codecs. Arrow and Parquet preserve null positions and pad short columns with nulls. Use fixed-width integers; characters become UTF-8 strings. |
| `npy`, `npz` | Rank-one `Series`, rank-two `Matrix` (f64), and `ComplexMatrix` (complex128 with `complex`). No pickle. NPY rejects nulls. `write_npz` stores named columns and a `__peroxide_frame_v1__` sidecar for labels, types and masks. NumPy sees the physical arrays, not the masks. |
| `fits` | Pure Rust. A 2D primary image or a scalar binary table after an empty primary HDU. Strings are printable ASCII without trailing spaces. Other readers must apply the `PER_VALID` column when `PERMASK` is true. |
| `nc-native` | Pure Rust CDF-1 and CDF-2. `write_nc_classic`, `write_nc_classic_64` and `read_nc` support one-dimensional classic numeric and byte-character variables. |
| `nc` / `netcdf` | Links system `libnetcdf` directly. `write_nc` defaults to NetCDF-4 with `nc`, CDF-1 with `nc-native` alone. With both, classic input uses the native reader. NetCDF reads raw values, not scale or fill attributes. Fill or drop nulls before writing. |
| `hdf5` | System HDF5 1.10 or later. `write_hdf5` and `read_hdf5` use a versioned Peroxide frame schema with validity datasets or `/matrix` for a 2D f64 matrix. Not a generic HDF5 table reader. |

Only `nc` and `hdf5` in this table require system format libraries. For `nc` install the netCDF-C development library on the linker search path. For `hdf5` install a C compiler, `pkg-config` and HDF5 development headers (`hdf5.pc`). On Debian or Ubuntu, install `libnetcdf-dev libhdf5-dev pkg-config build-essential`. On Arch Linux, install `netcdf hdf5 pkgconf base-devel`. Both native backends serialize library access through one lock within Peroxide.

## Install

Peroxide builds on **stable Rust 1.91 or later**.
The default profile is pure Rust; system libraries are only needed for the features listed in the [Pre-requisite](#pre-requisite) section.

```bash
cargo add peroxide                              # default (pure Rust)
cargo add peroxide --features "<FEATURES>"      # opt-in features
```

### Most common combinations

| Goal                                              | Command                                                                   |
| ------------------------------------------------- | ------------------------------------------------------------------------- |
| Linear algebra on Linux / Windows                 | `cargo add peroxide --features O3-openblas`                               |
| Linear algebra with system OpenBLAS               | `cargo add peroxide --features O3-openblas-system`                        |
| Linear algebra on macOS                           | `cargo add peroxide --features O3-accelerate`                             |
| Plotting via Python / matplotlib                  | `cargo add peroxide --features plot`                                      |
| DataFrame + Parquet I/O                           | `cargo add peroxide --features parquet`                                   |
| Full Linux scientific stack                       | `cargo add peroxide --features "O3-openblas plot nc csv parquet serde"`   |
| Full macOS scientific stack                       | `cargo add peroxide --features "O3-accelerate plot nc csv parquet serde"` |

### Available features

Most users only need the **composite flags** in the first table.
The remaining single-crate flags exist so advanced users can pull in just one optional dependency without enabling the rest.

**Composite flags (recommended)**

| Flag             | Requires                | Purpose                                                       |
| ---------------- | ----------------------- | ------------------------------------------------------------- |
| `O3-openblas`    | OpenBLAS (from source)  | BLAS / LAPACK accelerated linear algebra (Linux / Windows)    |
| `O3-openblas-system` | OpenBLAS (system)   | Same, linking the system-installed OpenBLAS via pkg-config    |
| `O3-accelerate`  | Apple Accelerate        | Same, using the Accelerate framework on macOS                 |
| `O3-mkl`         | Intel MKL               | Same, using Intel MKL                                         |
| `O3-netlib`      | Netlib                  | Same, using the reference Netlib BLAS                         |
| `plot`           | Python 3 + matplotlib   | High-level `Plot2D` API                                       |
| `nc`             | netCDF-C                | NetCDF-4 and classic files |
| `nc-native`      | (pure Rust)             | Classic CDF-1 and CDF-2 |
| `hdf5`           | HDF5, pkg-config, C compiler | Peroxide tables and matrices |
| `fits`           | (pure Rust)             | FITS images and binary tables |
| `npy` / `npz`    | (pure Rust)             | NumPy arrays and archives |
| `arrow-ipc`      | (pure Rust)             | Arrow IPC files and streams |
| `parquet-lite`   | (pure Rust)             | Parquet with Snappy |
| `parquet`        | bundled codecs          | Parquet with all default codecs |
| `complex`        | (pure Rust)             | Complex vectors / matrices + `cgemm` matmul                   |
| `num-complex`    | (pure Rust)             | 1D `fft` and `ifft` without complex matrices. Core convolution already uses the underlying crate. |
| `rustfft`        | (pure Rust)             | RustFFT for transforms and FFT convolution. Enables `complex`. |
| `parallel`       | (pure Rust)             | Parallel iterators on vectors / matrices                      |
| `csv`            | (pure Rust)             | CSV I/O for `DataFrame`                                       |
| `json`           | (pure Rust)             | JSON I/O for `DataFrame`                                      |
| `serde`          | (pure Rust)             | `serde` (de)serialization                                     |
| `rkyv`           | (pure Rust)             | `rkyv` zero-copy (de)serialization                            |
| `rand`           | (pure Rust)             | Random sampling stack: distributions, RNG wrappers, `rand()` constructors. **On by default**; disable with `default-features = false` to get the deterministic core (ODE, integration, splines, linear algebra) for sandboxed targets like wasm32 |

<details>
<summary><b>Advanced: single-crate flags</b></summary>

These flags enable one optional dependency in isolation.
Use them only if you want to depend on the underlying crate without the surrounding Peroxide API.

| Flag          | Underlying crate | Notes                                                       |
| ------------- | ---------------- | ----------------------------------------------------------- |
| `O3`          | `blas`, `lapack` | Bare BLAS / LAPACK FFI; bring your own `blas-src` / `lapack-src` |
| `blas`        | `blas`           | Raw BLAS bindings only                                      |
| `lapack`      | `lapack`         | Raw LAPACK bindings only                                    |
| `pyo3`        | `pyo3`           | Python 3 interop without the `Plot2D` API                   |
| `netcdf`      | system libnetcdf | Alias for `nc`                                              |
| `rayon`       | `rayon`          | Raw rayon dependency only                                   |
| `arrow`       | `arrow-array`, `arrow-schema` | Shared Arrow types, without the umbrella crate |
| `indexmap`    | `indexmap`       | Ordered JSON column storage, not required by Parquet |

</details>

## Examples

Runnable programs live in the [Peroxide repository's `examples/` directory](https://github.com/Axect/Peroxide/tree/master/examples), with longer worked notebooks in the companion [Peroxide_Gallery](https://github.com/Axect/Peroxide_Gallery) repository.
API reference and feature-specific guidance are published on [docs.rs/peroxide](https://docs.rs/peroxide).

## Release notes

See [RELEASES.md](./RELEASES.md).

## Contributing

See [CONTRIBUTING.md](./CONTRIBUTING.md).

## License

Peroxide is licensed under dual licenses: Apache License 2.0 and MIT License.

## Cite Peroxide

Hey there!
If you're using Peroxide in your research or project, you're not required to cite us.
But if you do, we'd be really grateful! 😊

Peroxide is described in a paper published in the [Journal of Open Source Software](https://doi.org/10.21105/joss.10366):

[![JOSS](https://joss.theoj.org/papers/10.21105/joss.10366/status.svg)](https://doi.org/10.21105/joss.10366)

```bibtex
@article{Kim2026,
  author    = {Kim, Tae-Geun and Comitini, Giorgio and Grage, Jonas and Joens, Benjamin and Schreiber, Marc and Sen, Soumya and Senthamarai, Russell R P and S\"{o}rng\r{a}rd, Johanna},
  title     = {Peroxide: A Batteries-Included Numerical Computing Library for {R}ust},
  journal   = {Journal of Open Source Software},
  publisher = {The Open Journal},
  volume    = {11},
  number    = {124},
  pages     = {10366},
  year      = {2026},
  doi       = {10.21105/joss.10366},
  url       = {https://doi.org/10.21105/joss.10366}
}
```

To cite one specific release rather than the paper, use the Zenodo archive:

[![DOI](https://zenodo.org/badge/130400565.svg)](https://zenodo.org/doi/10.5281/zenodo.10815823)

That badge resolves to the newest deposit, and each release page carries citation information in BibTeX, RIS, and APA.

So, if you want to acknowledge the work we've put into Peroxide, citing us would be a great way to do it! Thanks for considering it, we appreciate your support! 👍
