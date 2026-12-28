//! Walker's alias method (Vose's construction): sampling from a discrete
//! distribution in constant time, for sources spread over many voxels.

use crate::rng::Rng;

#[derive(Debug, Clone)]
pub struct AliasTable {
    /// Probability of keeping column i (else take `alias[i]`).
    prob: Vec<f64>,
    alias: Vec<u32>,
}

impl AliasTable {
    /// Table for weights ≥ 0 with a positive sum; `None` otherwise.
    pub fn new(weights: &[f64]) -> Option<AliasTable> {
        let n = weights.len();
        let total: f64 = weights.iter().sum();
        if n == 0 || total <= 0.0 || !total.is_finite() || weights.iter().any(|&w| w < 0.0) {
            return None;
        }
        let mut prob: Vec<f64> = weights.iter().map(|&w| w * n as f64 / total).collect();
        let mut alias = vec![0u32; n];
        let (mut small, mut large): (Vec<usize>, Vec<usize>) = (0..n).partition(|&i| prob[i] < 1.0);
        while let (Some(s), Some(&l)) = (small.pop(), large.last()) {
            alias[s] = l as u32;
            prob[l] -= 1.0 - prob[s];
            if prob[l] < 1.0 {
                large.pop();
                small.push(l);
            }
        }
        // what is left is 1 up to rounding
        for i in small.into_iter().chain(large) {
            prob[i] = 1.0;
        }
        Some(AliasTable { prob, alias })
    }

    pub fn len(&self) -> usize {
        self.prob.len()
    }

    pub fn is_empty(&self) -> bool {
        self.prob.is_empty()
    }

    /// An index with probability proportional to its weight.
    #[inline]
    pub fn sample(&self, rng: &mut impl Rng) -> usize {
        let u = rng.uniform() * self.prob.len() as f64;
        let i = (u as usize).min(self.prob.len() - 1);
        if u - (i as f64) < self.prob[i] {
            i
        } else {
            self.alias[i] as usize
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::{Philox, StreamRng};

    #[test]
    fn frequencies_follow_the_weights() {
        let w = [0.0, 1.0, 5.0, 0.5, 3.5, 0.0, 10.0];
        let t = AliasTable::new(&w).unwrap();
        let mut rng = Philox::stream(11, 0);
        let n = 2_000_000;
        let mut count = [0usize; 7];
        for _ in 0..n {
            count[t.sample(&mut rng)] += 1;
        }
        let total: f64 = w.iter().sum();
        // χ² over the bins with weight
        let mut chi2 = 0.0;
        for (i, &c) in count.iter().enumerate() {
            let e = n as f64 * w[i] / total;
            if w[i] == 0.0 {
                assert_eq!(c, 0, "bin {i}");
            } else {
                chi2 += (c as f64 - e).powi(2) / e;
            }
        }
        // 4 degrees of freedom: P(χ² > 23) ≈ 1e-4
        assert!(chi2 < 23.0, "χ² = {chi2}");
        assert!(AliasTable::new(&[0.0, 0.0]).is_none());
        assert!(AliasTable::new(&[1.0, -1.0]).is_none());
        assert_eq!(AliasTable::new(&[2.0]).unwrap().sample(&mut rng), 0);
    }
}
