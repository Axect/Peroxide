//! BLAS and LAPACK routines that are safe to call from several threads
//!
//! `openblas-src` reads `OPENBLAS_NUM_THREADS` when it builds OpenBLAS. With `1`, OpenBLAS is
//! compiled without threads and, unless `OPENBLAS_USE_LOCKING` is set, without locks. Concurrent
//! calls then share work buffers and silently return wrong results. OpenBLAS also warns of data
//! corruption by concurrent calls for its OpenMP build. So only one call at a time is allowed
//! unless it is built with pthreads, the default. Other backends are expected to be thread-safe.

use std::sync::{Mutex, MutexGuard, PoisonError};

static OPENBLAS: Mutex<()> = Mutex::new(());

#[cfg(all(feature = "O3-openblas", not(feature = "O3-openblas-system")))]
fn needs_lock() -> bool {
    extern "C" {
        fn openblas_get_parallel() -> std::os::raw::c_int;
    }
    // SAFETY: takes no arguments and returns a constant of the build: 0 without threads,
    // 1 with pthreads, 2 with OpenMP
    unsafe { openblas_get_parallel() != 1 }
}

#[cfg(not(all(feature = "O3-openblas", not(feature = "O3-openblas-system"))))]
fn needs_lock() -> bool {
    false
}

fn lock() -> Option<MutexGuard<'static, ()>> {
    if needs_lock() {
        // The mutex protects no data, so a panic can't leave it in an invalid state
        Some(OPENBLAS.lock().unwrap_or_else(PoisonError::into_inner))
    } else {
        None
    }
}

macro_rules! locked {
    ($($library:ident::$name:ident($($arg:ident: $ty:ty),*);)*) => {
        $(
            #[allow(clippy::too_many_arguments)]
            pub(crate) unsafe fn $name($($arg: $ty),*) {
                let _guard = lock();
                $library::$name($($arg),*)
            }
        )*
    };
}

// The level 1 routines used in Peroxide (`daxpy`, `ddot`, `dnrm2`, `idamax`) don't use work buffers
locked! {
    blas::dgemm(transa: u8, transb: u8, m: i32, n: i32, k: i32, alpha: f64, a: &[f64], lda: i32, b: &[f64], ldb: i32, beta: f64, c: &mut [f64], ldc: i32);
    blas::dgemv(trans: u8, m: i32, n: i32, alpha: f64, a: &[f64], lda: i32, x: &[f64], incx: i32, beta: f64, y: &mut [f64], incy: i32);
    lapack::dgecon(norm: u8, n: i32, a: &[f64], lda: i32, anorm: f64, rcond: &mut f64, work: &mut [f64], iwork: &mut [i32], info: &mut i32);
    lapack::dgeqrf(m: i32, n: i32, a: &mut [f64], lda: i32, tau: &mut [f64], work: &mut [f64], lwork: i32, info: &mut i32);
    lapack::dgesvd(jobu: u8, jobvt: u8, m: i32, n: i32, a: &mut [f64], lda: i32, s: &mut [f64], u: &mut [f64], ldu: i32, vt: &mut [f64], ldvt: i32, work: &mut [f64], lwork: i32, info: &mut i32);
    lapack::dgetrf(m: i32, n: i32, a: &mut [f64], lda: i32, ipiv: &mut [i32], info: &mut i32);
    lapack::dgetri(n: i32, a: &mut [f64], lda: i32, ipiv: &[i32], work: &mut [f64], lwork: i32, info: &mut i32);
    lapack::dgetrs(trans: u8, n: i32, nrhs: i32, a: &[f64], lda: i32, ipiv: &[i32], b: &mut [f64], ldb: i32, info: &mut i32);
    lapack::dorgqr(m: i32, n: i32, k: i32, a: &mut [f64], lda: i32, tau: &[f64], work: &mut [f64], lwork: i32, info: &mut i32);
    lapack::dpotrf(uplo: u8, n: i32, a: &mut [f64], lda: i32, info: &mut i32);
}
