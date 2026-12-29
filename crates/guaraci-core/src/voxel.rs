//! Regular voxel grids: the interior of a voxelised volume (a CT image, a
//! segmented phantom).
//!
//! A grid is placed in a box volume of the geometry tree; its coordinates are
//! local to the centre of that box, which spans `[-half, half]` with
//! `half = dims · spacing / 2`. Every voxel holds an index into the grid's
//! material list. Neighbouring voxels of the same material form one region
//! for the charged-particle steps: [`VoxelGrid::dist_to_change`] walks the
//! voxels along a ray (Amanatides & Woo 1987) up to the first one of another
//! material, and [`VoxelGrid::safety`] reads a Chebyshev distance map built
//! once, so that a step is shortened only by real material boundaries.

use crate::geometry::INF;
use crate::vec3::Vec3;

/// Label of the voxels that belong to no organ.
pub const NO_ORGAN: u16 = u16::MAX;

/// The largest value stored in the distance map (voxels).
const MAX_CHEBYSHEV: u8 = u8::MAX;

#[derive(Debug, Clone)]
pub struct VoxelGrid {
    pub dims: [usize; 3],
    /// Voxel size, cm.
    pub spacing: Vec3,
    /// Half size of the grid box, cm.
    pub half: Vec3,
    inv_spacing: Vec3,
    /// Local material index of each voxel, x fastest.
    pub cells: Vec<u16>,
    /// Problem material of each local index.
    pub materials: Vec<usize>,
    /// Organ of each voxel (index into `organs`, or [`NO_ORGAN`]), x fastest;
    /// segmented images only.
    pub labels: Option<Vec<u16>>,
    /// Organ names.
    pub organs: Vec<String>,
    /// Named groups of organs (`kidneys`: cortex, medulla, pelvis...).
    pub groups: Vec<(String, Vec<u16>)>,
    /// Per voxel: every voxel within this Chebyshev distance (in voxels) has
    /// the same material.
    chebyshev: Vec<u8>,
}

impl VoxelGrid {
    /// Build a grid. `cells` holds local material indices (into `materials`),
    /// x fastest. Panics if the sizes do not match.
    pub fn new(dims: [usize; 3], spacing: Vec3, cells: Vec<u16>, materials: Vec<usize>) -> VoxelGrid {
        let n = dims[0] * dims[1] * dims[2];
        assert!(n > 0, "empty voxel grid");
        assert_eq!(cells.len(), n, "voxel count does not match the grid size");
        assert!(
            cells.iter().all(|&c| (c as usize) < materials.len()),
            "voxel material index out of range"
        );
        let size = Vec3::new(
            dims[0] as f64 * spacing.x,
            dims[1] as f64 * spacing.y,
            dims[2] as f64 * spacing.z,
        );
        let chebyshev = chebyshev_map(dims, &cells);
        VoxelGrid {
            dims,
            spacing,
            half: size * 0.5,
            inv_spacing: Vec3::new(1.0 / spacing.x, 1.0 / spacing.y, 1.0 / spacing.z),
            cells,
            materials,
            labels: None,
            organs: Vec::new(),
            groups: Vec::new(),
            chebyshev,
        }
    }

    /// Attach organs: `labels[i]` is the index into `organs` of voxel i, or
    /// [`NO_ORGAN`].
    pub fn with_organs(mut self, labels: Vec<u16>, organs: Vec<String>) -> VoxelGrid {
        assert_eq!(
            labels.len(),
            self.cells.len(),
            "label count does not match the grid size"
        );
        assert!(labels.iter().all(|&l| l == NO_ORGAN || (l as usize) < organs.len()));
        self.labels = Some(labels);
        self.organs = organs;
        self
    }

    /// Add named groups of organs (indices into `organs`).
    pub fn with_groups(mut self, groups: Vec<(String, Vec<u16>)>) -> VoxelGrid {
        assert!(groups
            .iter()
            .all(|g| g.1.iter().all(|&o| (o as usize) < self.organs.len())));
        self.groups = groups;
        self
    }

    /// Index of the organ called `name`.
    pub fn organ(&self, name: &str) -> Option<usize> {
        self.organs.iter().position(|o| o == name)
    }

    /// The organs called `name`: one organ, or the members of a group.
    pub fn organ_set(&self, name: &str) -> Option<Vec<u16>> {
        if let Some(i) = self.organ(name) {
            return Some(vec![i as u16]);
        }
        self.groups.iter().find(|g| g.0 == name).map(|g| g.1.clone())
    }

    /// Every organ and group name, for messages.
    pub fn organ_names(&self) -> impl Iterator<Item = &str> {
        self.organs
            .iter()
            .map(String::as_str)
            .chain(self.groups.iter().map(|g| g.0.as_str()))
    }

    pub fn len(&self) -> usize {
        self.cells.len()
    }

    pub fn is_empty(&self) -> bool {
        self.cells.is_empty()
    }

    /// Volume of one voxel, cm³.
    pub fn voxel_volume(&self) -> f64 {
        self.spacing.x * self.spacing.y * self.spacing.z
    }

    #[inline]
    fn flat(&self, i: usize, j: usize, k: usize) -> usize {
        i + self.dims[0] * (j + self.dims[1] * k)
    }

    /// Voxel indices of the local point `p`, clamped to the grid (points on
    /// or just outside the faces belong to the outer voxels).
    #[inline]
    pub fn ijk(&self, p: Vec3) -> [usize; 3] {
        let r = (p + self.half).mul_elem(self.inv_spacing);
        let c = |x: f64, n: usize| (x.max(0.0) as usize).min(n - 1);
        [c(r.x, self.dims[0]), c(r.y, self.dims[1]), c(r.z, self.dims[2])]
    }

    /// Flat index of the voxel holding the local point `p` (clamped).
    #[inline]
    pub fn index(&self, p: Vec3) -> usize {
        let [i, j, k] = self.ijk(p);
        self.flat(i, j, k)
    }

    /// Problem material at the local point `p`.
    #[inline]
    pub fn material_at(&self, p: Vec3) -> usize {
        self.materials[self.cells[self.index(p)] as usize]
    }

    /// Local coordinates of the centre of voxel `[i, j, k]`.
    pub fn center_of(&self, ijk: [usize; 3]) -> Vec3 {
        Vec3::new(
            (ijk[0] as f64 + 0.5) * self.spacing.x,
            (ijk[1] as f64 + 0.5) * self.spacing.y,
            (ijk[2] as f64 + 0.5) * self.spacing.z,
        ) - self.half
    }

    /// Voxel indices `[i, j, k]` of a flat index.
    pub fn unflat(&self, idx: usize) -> [usize; 3] {
        let (nx, ny) = (self.dims[0], self.dims[1]);
        [idx % nx, idx / nx % ny, idx / (nx * ny)]
    }

    /// Lower bound of the distance from the local point `p` to the nearest
    /// voxel of another material (not counting the grid faces, which are the
    /// surface of the volume).
    pub fn safety(&self, p: Vec3) -> f64 {
        let [i, j, k] = self.ijk(p);
        // voxels the sweep did not reach are at least MAX_CHEBYSHEV voxels
        // from any other material (or the whole grid is one material)
        let m = self.chebyshev[self.flat(i, j, k)] as f64;
        // every voxel within m voxels of [i, j, k] has the same material: the
        // block of them is the region the point can safely move in
        let lo = self.center_of([i, j, k]) - self.spacing * (0.5 + m);
        let hi = self.center_of([i, j, k]) + self.spacing * (0.5 + m);
        let d = (p - lo).min_elem().min((hi - p).min_elem());
        d.max(0.0)
    }

    /// Distance from the local point `p` along `d` (unit) to the first voxel
    /// whose material differs from the one at `p`, or `INF` if the ray leaves
    /// the grid first. The walk stops once it has gone farther than `limit`
    /// (and then returns a distance of at least `limit`).
    pub fn dist_to_change(&self, p: Vec3, d: Vec3, limit: f64) -> f64 {
        let mut ijk = self.ijk(p);
        let start = self.cells[self.flat(ijk[0], ijk[1], ijk[2])];
        let r = (p + self.half).mul_elem(self.inv_spacing);
        let (pa, da, sa) = (r.to_array(), d.to_array(), self.spacing.to_array());
        let mut step = [0i64; 3];
        let mut t_max = [INF; 3];
        let mut t_delta = [INF; 3];
        for a in 0..3 {
            if da[a] > 0.0 {
                step[a] = 1;
                t_max[a] = ((ijk[a] as f64 + 1.0) - pa[a]) * sa[a] / da[a];
                t_delta[a] = sa[a] / da[a];
            } else if da[a] < 0.0 {
                step[a] = -1;
                t_max[a] = (ijk[a] as f64 - pa[a]) * sa[a] / da[a];
                t_delta[a] = -sa[a] / da[a];
            }
            t_max[a] = t_max[a].max(0.0);
        }
        loop {
            let a = if t_max[0] <= t_max[1] && t_max[0] <= t_max[2] {
                0
            } else if t_max[1] <= t_max[2] {
                1
            } else {
                2
            };
            let t = t_max[a];
            if t == INF {
                return INF;
            }
            if t > limit {
                return t;
            }
            let next = ijk[a] as i64 + step[a];
            if next < 0 || next >= self.dims[a] as i64 {
                return INF;
            }
            ijk[a] = next as usize;
            if self.cells[self.flat(ijk[0], ijk[1], ijk[2])] != start {
                return t;
            }
            t_max[a] += t_delta[a];
        }
    }

    /// The problem materials present in the grid (each once).
    pub fn used_materials(&self) -> Vec<usize> {
        let mut used = vec![false; self.materials.len()];
        for &c in &self.cells {
            used[c as usize] = true;
        }
        let mut out: Vec<usize> = used
            .iter()
            .enumerate()
            .filter(|(_, &u)| u)
            .map(|(i, _)| self.materials[i])
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }
}

/// For every voxel, the largest Chebyshev radius (in voxels, at most
/// [`MAX_CHEBYSHEV`]) of the cube around it whose voxels all have its material.
///
/// Voxels next to (26-neighbourhood) a voxel of another material are the
/// seeds at 0; a breadth-first sweep over the 26-neighbourhood then gives
/// each voxel its Chebyshev distance to the nearest seed, which is exactly
/// that radius: a voxel of another material at Chebyshev distance m would put
/// a seed at distance m − 1 on the straight path to it.
fn chebyshev_map(dims: [usize; 3], cells: &[u16]) -> Vec<u8> {
    let [nx, ny, nz] = dims;
    let flat = |i: usize, j: usize, k: usize| i + nx * (j + ny * k);
    let mut dist = vec![MAX_CHEBYSHEV; cells.len()];
    let mut queue = std::collections::VecDeque::new();
    let neighbours = |i: usize, j: usize, k: usize, f: &mut dyn FnMut(usize)| {
        for dk in -1i64..=1 {
            for dj in -1i64..=1 {
                for di in -1i64..=1 {
                    if di == 0 && dj == 0 && dk == 0 {
                        continue;
                    }
                    let (a, b, c) = (i as i64 + di, j as i64 + dj, k as i64 + dk);
                    if a < 0 || b < 0 || c < 0 || a >= nx as i64 || b >= ny as i64 || c >= nz as i64 {
                        continue;
                    }
                    f(flat(a as usize, b as usize, c as usize));
                }
            }
        }
    };
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let me = flat(i, j, k);
                let mut seed = false;
                neighbours(i, j, k, &mut |n| seed |= cells[n] != cells[me]);
                if seed {
                    dist[me] = 0;
                    queue.push_back(me);
                }
            }
        }
    }
    while let Some(me) = queue.pop_front() {
        let next = dist[me] + 1;
        if next == MAX_CHEBYSHEV {
            continue;
        }
        let (i, j, k) = (me % nx, me / nx % ny, me / (nx * ny));
        neighbours(i, j, k, &mut |n| {
            if dist[n] > next {
                dist[n] = next;
                queue.push_back(n);
            }
        });
    }
    dist
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::{Philox, Rng, StreamRng};

    /// 10 × 8 × 6 grid of 1 × 2 × 3 mm voxels: material 0 everywhere except
    /// a block of material 1 (voxels i in 4..7, j in 2..5, k in 1..4).
    fn block_grid() -> VoxelGrid {
        let dims = [10, 8, 6];
        let mut cells = vec![0u16; 480];
        for k in 1..4 {
            for j in 2..5 {
                for i in 4..7 {
                    cells[i + 10 * (j + 8 * k)] = 1;
                }
            }
        }
        VoxelGrid::new(dims, Vec3::new(0.1, 0.2, 0.3), cells, vec![7, 9])
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-12
    }

    #[test]
    fn indexing() {
        let g = block_grid();
        assert!(close(g.half.x, 0.5) && close(g.half.y, 0.8) && close(g.half.z, 0.9));
        // the corner voxel and the far corner, with clamping outside
        assert_eq!(g.ijk(Vec3::new(-0.5, -0.8, -0.9)), [0, 0, 0]);
        assert_eq!(g.ijk(Vec3::new(0.5, 0.8, 0.9)), [9, 7, 5]);
        assert_eq!(g.ijk(Vec3::new(9.0, -9.0, 0.0)), [9, 0, 3]);
        let c = g.center_of([5, 3, 2]);
        assert_eq!(g.ijk(c), [5, 3, 2]);
        assert_eq!(g.material_at(c), 9);
        assert_eq!(g.material_at(g.center_of([0, 0, 0])), 7);
        assert_eq!(g.unflat(g.index(c)), [5, 3, 2]);
    }

    #[test]
    fn distance_to_the_next_material() {
        let g = block_grid();
        let x = Vec3::new(1.0, 0.0, 0.0);
        // from the centre of voxel [1, 3, 2] along +x the block starts at i = 4
        let p = g.center_of([1, 3, 2]);
        assert!(close(g.dist_to_change(p, x, INF), 0.25));
        // inside the block: it ends at i = 7
        let p = g.center_of([4, 3, 2]);
        assert!(close(g.dist_to_change(p, x, INF), 0.25));
        // along -x from voxel [1, ...] the ray leaves the grid without a change
        assert_eq!(g.dist_to_change(g.center_of([1, 3, 2]), -x, INF), INF);
        // a short limit stops the walk early with a distance beyond the limit
        let p = g.center_of([0, 0, 0]);
        let d = g.dist_to_change(p, x, 0.12);
        assert!(d >= 0.12 && d.is_finite());
        // oblique: compare with a fine march along the ray
        let mut rng = Philox::stream(3, 0);
        for _ in 0..3000 {
            let p = Vec3::new(
                (2.0 * rng.uniform() - 1.0) * 0.5,
                (2.0 * rng.uniform() - 1.0) * 0.8,
                (2.0 * rng.uniform() - 1.0) * 0.9,
            );
            let c: f64 = 2.0 * rng.uniform() - 1.0;
            let ph = std::f64::consts::TAU * rng.uniform();
            let s = (1.0 - c * c).sqrt();
            let d = Vec3::new(s * ph.cos(), s * ph.sin(), c);
            let got = g.dist_to_change(p, d, INF);
            let m0 = g.material_at(p);
            let inside = |q: Vec3| q.x.abs() < 0.5 && q.y.abs() < 0.8 && q.z.abs() < 0.9;
            let step = 1e-4;
            let mut t = 0.0;
            let mut want = INF;
            while inside(p + d * t) {
                if g.material_at(p + d * t) != m0 {
                    want = t;
                    break;
                }
                t += step;
            }
            if want == INF {
                assert!(got == INF || !inside(p + d * (got + step)), "{p:?} {d:?} {got}");
            } else {
                assert!((got - want).abs() <= 1.5 * step, "{p:?} {d:?} {got} vs {want}");
            }
        }
    }

    #[test]
    fn safety_bounds_the_distance() {
        let g = block_grid();
        let mut rng = Philox::stream(4, 0);
        for _ in 0..5000 {
            let p = Vec3::new(
                (2.0 * rng.uniform() - 1.0) * 0.5,
                (2.0 * rng.uniform() - 1.0) * 0.8,
                (2.0 * rng.uniform() - 1.0) * 0.9,
            );
            let c: f64 = 2.0 * rng.uniform() - 1.0;
            let ph = std::f64::consts::TAU * rng.uniform();
            let s = (1.0 - c * c).sqrt();
            let d = Vec3::new(s * ph.cos(), s * ph.sin(), c);
            assert!(g.safety(p) <= g.dist_to_change(p, d, INF) + 1e-12, "{p:?}");
        }
        // the block starts 2.5 voxels (0.25 cm) from the centre of [1, 3, 2]
        // along +x, and the cube of radius 2 around that voxel is uniform:
        // the safety is exact there
        let p = g.center_of([1, 3, 2]);
        assert!(close(g.safety(p), 0.25));
        // a voxel next to the block has safety up to its own faces
        let p = g.center_of([3, 3, 2]);
        assert!(close(g.safety(p), 0.05));
        // a uniform grid has a large safety
        let u = VoxelGrid::new([3, 3, 3], Vec3::new(1.0, 1.0, 1.0), vec![0; 27], vec![0]);
        assert!(u.safety(Vec3::ZERO) > 100.0);
    }
}
