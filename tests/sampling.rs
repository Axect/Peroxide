#![cfg(feature = "rand")]

use peroxide::fuga::*;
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
    assert_eq!(Bernoulli(0.5f64).sample_with_rng(&mut rng, 4), vec![0f64; 4]);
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
    assert!(Bernoulli(0f64).sample_with_rng(&mut rng, 10_000).iter().all(|&x| x == 0f64));
    assert!(Bernoulli(1f64).sample_with_rng(&mut rng, 10_000).iter().all(|&x| x == 1f64));
}

fn bump(x: f64) -> f64 {
    if (0f64..=2f64).contains(&x) {
        -(x - 1f64).powi(2) + 1f64
    } else {
        0f64
    }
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
