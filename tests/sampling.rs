#![cfg(feature = "rand")]

use peroxide::fuga::*;
use rand::rngs::SmallRng;
use rand::RngCore;

/// Rng whose every output word is zero, so closed-range float draws return
/// their lower bound exactly.
#[derive(Clone)]
struct ZeroRng;

impl RngCore for ZeroRng {
    fn next_u32(&mut self) -> u32 {
        0
    }
    fn next_u64(&mut self) -> u64 {
        0
    }
    fn fill_bytes(&mut self, dst: &mut [u8]) {
        dst.fill(0);
    }
}

/// Rng whose every output word is all ones, the largest possible draw.
#[derive(Clone)]
struct MaxRng;

impl RngCore for MaxRng {
    fn next_u32(&mut self) -> u32 {
        u32::MAX
    }
    fn next_u64(&mut self) -> u64 {
        u64::MAX
    }
    fn fill_bytes(&mut self, dst: &mut [u8]) {
        dst.fill(u8::MAX);
    }
}

#[test]
fn bernoulli_extremes_on_largest_draw() {
    let mut rng = MaxRng;
    assert_eq!(Bernoulli(1f64).sample_with_rng(&mut rng, 4), vec![1f64; 4]);
    assert_eq!(Bernoulli(0f64).sample_with_rng(&mut rng, 4), vec![0f64; 4]);
    assert_eq!(
        Bernoulli(0.5f64).sample_with_rng(&mut rng, 4),
        vec![0f64; 4]
    );
}

#[test]
fn bernoulli_zero_never_succeeds_on_lowest_draw() {
    let mut rng = ZeroRng;
    assert_eq!(Bernoulli(0f64).sample_with_rng(&mut rng, 4), vec![0f64; 4]);
    assert_eq!(Bernoulli(1f64).sample_with_rng(&mut rng, 4), vec![1f64; 4]);
}

#[test]
fn bernoulli_extremes_with_seeded_rng() {
    let mut rng = smallrng_from_seed(7);
    assert!(Bernoulli(0f64)
        .sample_with_rng(&mut rng, 10_000)
        .iter()
        .all(|&x| x == 0f64));
    assert!(Bernoulli(1f64)
        .sample_with_rng(&mut rng, 10_000)
        .iter()
        .all(|&x| x == 1f64));
}

fn bump(x: f64) -> f64 {
    if (0f64..=2f64).contains(&x) {
        -(x - 1f64).powi(2) + 1f64
    } else {
        0f64
    }
}

/// Rng that returns `zeros` all-zero words before handing over to a seeded rng.
#[derive(Clone)]
struct ZeroThen {
    zeros: usize,
    rest: SmallRng,
}

impl RngCore for ZeroThen {
    fn next_u32(&mut self) -> u32 {
        self.next_u64() as u32
    }
    fn next_u64(&mut self) -> u64 {
        if self.zeros > 0 {
            self.zeros -= 1;
            0
        } else {
            self.rest.next_u64()
        }
    }
    fn fill_bytes(&mut self, dst: &mut [u8]) {
        for b in dst.iter_mut() {
            *b = self.next_u64() as u8;
        }
    }
}

#[test]
fn prs_rejects_zero_density_on_zero_draw() -> anyhow::Result<()> {
    // Density x on [0, 1]: the all-zero words propose x = 0 with y = 0, which
    // must be rejected since f(0) = 0.
    let ramp = |x: f64| if (0f64..=1f64).contains(&x) { x } else { 0f64 };
    let mut rng = ZeroThen {
        zeros: 16,
        rest: smallrng_from_seed(3),
    };
    let s = prs_with_rng(ramp, 1, (0f64, 1f64), 1, 0.1, &mut rng)?;
    assert!(
        s[0] > 0f64 && s[0] <= 1f64,
        "accepted zero density at {}",
        s[0]
    );
    Ok(())
}

#[test]
fn prs_zero_samples_returns_empty() -> anyhow::Result<()> {
    let mut rng = smallrng_from_seed(42);
    assert!(prs_with_rng(bump, 0, (-1f64, 3f64), 50, 1e-4, &mut rng)?.is_empty());
    assert!(prs(bump, 0, (-1f64, 3f64), 50, 1e-4)?.is_empty());
    Ok(())
}

#[test]
fn prs_zero_samples_still_validates_input() {
    let mut rng = smallrng_from_seed(42);
    assert!(prs_with_rng(|_| 0f64, 0, (0f64, 1f64), 10, 1e-4, &mut rng).is_err());
}

#[test]
fn dirichlet_empty_shapes() {
    let mut rng = smallrng_from_seed(1);
    let s = Dirichlet(Vec::<f64>::new()).sample_with_rng(&mut rng, 3);
    assert_eq!((s.nrow(), s.ncol()), (3, 0));
    // No draw happens for n = 0, so invalid parameters are not reached.
    let s = Dirichlet(vec![-1f64, 2f64]).sample_with_rng(&mut rng, 0);
    assert_eq!((s.nrow(), s.ncol()), (0, 2));
}

#[test]
fn dirichlet_rows_on_simplex() {
    let mut rng = smallrng_from_seed(5);
    let s = Dirichlet(vec![0.2, 1.0, 4.0]).sample_with_rng(&mut rng, 500);
    for i in 0..s.nrow() {
        let row = s.row(i);
        assert!(row.iter().all(|&x| (0f64..=1f64).contains(&x)));
        assert!((row.iter().sum::<f64>() - 1f64).abs() < 1e-12);
    }
}

#[test]
fn prs_samples_stay_in_support() -> anyhow::Result<()> {
    let mut rng = smallrng_from_seed(11);
    let s = prs_with_rng(bump, 5000, (-1f64, 3f64), 7, 1e-3, &mut rng)?;
    assert_eq!(s.len(), 5000);
    assert!(s.iter().all(|&x| bump(x) > 0f64));
    Ok(())
}
