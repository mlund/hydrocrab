// SPDX-License-Identifier: MIT OR Apache-2.0

//! Filling and shell models of a primary model (`docs/re/shell.md`).

use crate::geometry::radius_of_gyration;
use crate::{Bead, Error, SigmaRange};
use nalgebra::Vector3;

/// Lattice sites allowed per filling (one byte each).
const MAX_LATTICE_SITES: usize = 200_000_000;

/// Hexagonal close packing of spheres of radius σ: rows 2σ apart along x, √3σ along y,
/// layers √(8/3)σ along z, with alternate rows and layers offset.
struct HcpLattice {
    sigma: f64,
    pitch: Vector3<f64>,
    counts: [usize; 3],
}

impl HcpLattice {
    /// Lattice over the box `[0, extent]` (primary model shifted to start at the origin).
    fn covering(extent: Vector3<f64>, sigma: f64) -> Self {
        let pitch = Vector3::new(2.0, 3.0_f64.sqrt(), (8.0_f64 / 3.0).sqrt()) * sigma;
        let counts = [
            ((extent.x + pitch.x) / pitch.x) as usize,
            (extent.y / pitch.y) as usize + 1,
            (extent.z / pitch.z) as usize + 1,
        ];
        Self {
            sigma,
            pitch,
            counts,
        }
    }

    /// Site of 0-based indices `(i, j, k)`.
    fn site(&self, [i, j, k]: [usize; 3]) -> Vector3<f64> {
        let s = self.sigma;
        let even_row = j % 2 == 0;
        let odd_layer = k % 2 == 1;
        Vector3::new(
            self.pitch.x * i as f64
                + if even_row { s } else { 0.0 }
                + if odd_layer { s } else { 0.0 },
            s + self.pitch.y * j as f64 + if odd_layer { s / 3.0_f64.sqrt() } else { 0.0 },
            s + self.pitch.z * k as f64,
        )
    }

    const fn flat(&self, [i, j, k]: [usize; 3]) -> usize {
        i + self.counts[0] * (j + self.counts[1] * k)
    }

    fn contains(&self, index: [usize; 3]) -> bool {
        index.iter().zip(&self.counts).all(|(i, n)| i < n)
    }

    /// Indices whose sites may fall within `[low, high]`, padded one site for the offsets.
    fn indices_near(
        &self,
        low: Vector3<f64>,
        high: Vector3<f64>,
    ) -> impl Iterator<Item = [usize; 3]> {
        let range = |axis: usize| {
            let first =
                (((low[axis] - self.sigma) / self.pitch[axis]).floor() - 1.0).max(0.0) as usize;
            let last = ((high[axis] / self.pitch[axis]).ceil() as usize + 1).min(self.counts[axis]);
            first..last
        };
        let (xs, ys, zs) = (range(0), range(1), range(2));
        zs.flat_map(move |k| {
            let xs = xs.clone();
            ys.clone()
                .flat_map(move |j| xs.clone().map(move |i| [i, j, k]))
        })
    }

    /// The 26 surrounding indices; every close-packed neighbour is among them.
    fn surrounding(&self, [i, j, k]: [usize; 3]) -> impl Iterator<Item = [usize; 3]> + '_ {
        let step = |x: usize, d: i64| x.checked_add_signed(d as isize);
        (-1..=1)
            .flat_map(|dk| (-1..=1).flat_map(move |dj| (-1..=1).map(move |di| [di, dj, dk])))
            .filter(|&d| d != [0, 0, 0])
            .filter_map(move |[di, dj, dk]| Some([step(i, di)?, step(j, dj)?, step(k, dk)?]))
            .filter(|&index| self.contains(index))
    }
}

/// Lattice spheres of radius σ whose centres lie inside the primary model.
pub struct Filling {
    lattice: HcpLattice,
    /// Occupancy of every lattice site.
    occupied: Vec<bool>,
    /// Occupied sites in HYDROPRO's order: layer, then row, then position in row.
    sites: Vec<[usize; 3]>,
    /// Filling frame → input frame.
    pub shift: Vector3<f64>,
}

impl Filling {
    /// Primary beads must share one radius, as HYDROPRO's do. The model is first shifted so
    /// its box starts at the origin; the filling stays in that frame.
    pub fn new(primary: &[Bead], sigma: f64) -> Result<Self, Error> {
        if !(sigma.is_finite() && sigma > 0.0) {
            return Err(Error::InvalidModel);
        }
        let radius = primary.first().map_or(0.0, |b| b.radius);
        let start = primary
            .iter()
            .map(Bead::centre)
            .fold(Vector3::repeat(f64::INFINITY), |a, c| a.inf(&c));
        let shift = start - Vector3::repeat(radius);
        let centres: Vec<Vector3<f64>> = primary.iter().map(|b| b.centre() - shift).collect();
        let extent = centres
            .iter()
            .fold(Vector3::zeros(), |a: Vector3<f64>, c| a.sup(c))
            + Vector3::repeat(radius);
        let lattice = HcpLattice::covering(extent, sigma);

        // A σ far below the model size would need an impossible lattice.
        let sites = lattice
            .counts
            .iter()
            .try_fold(1_usize, |n, &c| n.checked_mul(c))
            .filter(|&n| n <= MAX_LATTICE_SITES);
        let mut occupied = vec![false; sites.ok_or(Error::OutOfMemory)?];
        let reach = Vector3::repeat(radius);
        for &c in &centres {
            for index in lattice.indices_near(c - reach, c + reach) {
                if (lattice.site(index) - c).norm_squared() <= radius * radius
                    && let Some(cell) = occupied.get_mut(lattice.flat(index))
                {
                    *cell = true;
                }
            }
        }
        let [nx, ny, nz] = lattice.counts;
        let sites = (0..nz)
            .flat_map(|k| (0..ny).flat_map(move |j| (0..nx).map(move |i| [i, j, k])))
            .filter(|&index| occupied.get(lattice.flat(index)).copied().unwrap_or(false))
            .collect();
        Ok(Self {
            lattice,
            occupied,
            sites,
            shift,
        })
    }

    pub const fn sigma(&self) -> f64 {
        self.lattice.sigma
    }

    pub const fn len(&self) -> usize {
        self.sites.len()
    }

    fn centres(&self) -> impl Iterator<Item = Vector3<f64>> + '_ {
        self.sites.iter().map(|&index| self.lattice.site(index))
    }

    /// Point-mass radius of gyration of the filling centres.
    pub fn radius_of_gyration(&self) -> f64 {
        radius_of_gyration(&self.centres().collect::<Vec<_>>())
    }

    /// Filling spheres with fewer than 12 neighbours (full close packing) touching them.
    pub fn shell(&self) -> Vec<Bead> {
        let cutoff = 2.1 * self.sigma(); // between first (2σ) and second (2√2σ) neighbours
        let is_occupied = |index| {
            self.occupied
                .get(self.lattice.flat(index))
                .copied()
                .unwrap_or(false)
        };
        self.sites
            .iter()
            .filter(|&&index| {
                let here = self.lattice.site(index);
                let neighbours = self
                    .lattice
                    .surrounding(index)
                    .filter(|&other| {
                        is_occupied(other) && (self.lattice.site(other) - here).norm() <= cutoff
                    })
                    .count();
                neighbours < 12
            })
            .map(|&index| Bead {
                position: self.lattice.site(index).into(),
                radius: self.sigma(),
            })
            .collect()
    }
}

impl SigmaRange {
    /// The σ values to build shells at, largest first.
    pub(crate) fn resolve(self, primary: &[Bead]) -> Result<Vec<f64>, Error> {
        match self {
            Self::Auto => automatic_sigmas(primary),
            Self::Linear { count, min, max }
                if count > 0 && min > 0.0 && min <= max && max.is_finite() =>
            {
                Ok(evenly_spaced(count, min, max))
            }
            Self::Linear { .. } => Err(Error::InvalidModel),
        }
        .map(|mut sigmas| {
            // Largest first: the last, finest shell supplies what isn't extrapolated.
            sigmas.sort_by(|a, b| b.total_cmp(a));
            sigmas
        })
    }
}

/// Six σ from a shell of 200–400 beads down to one of 1800–2000, largest first: coarse
/// enough to be cheap, fine enough to extrapolate (HYDROPRO's automatic choice).
fn automatic_sigmas(primary: &[Bead]) -> Result<Vec<f64>, Error> {
    let centres: Vec<Vector3<f64>> = primary.iter().map(Bead::centre).collect();
    // A single bead has no spread; its diameter sets the scale instead.
    let diameter = 2.0 * primary.first().map_or(0.0, |b| b.radius);
    let size = (2.0 * radius_of_gyration(&centres)).max(diameter);
    let largest = search_sigma(primary, size / 20.0, 200..=400)?;
    let smallest = search_sigma(primary, size / 2000.0_f64.sqrt(), 1800..=2000)?;
    Ok(evenly_spaced(6, smallest, largest))
}

/// `count` values from `largest` down to `smallest`.
fn evenly_spaced(count: usize, smallest: f64, largest: f64) -> Vec<f64> {
    let step = if count > 1 {
        (largest - smallest) / (count - 1) as f64
    } else {
        0.0
    };
    (0..count).map(|m| largest - m as f64 * step).collect()
}

/// σ whose shell size falls in `target`, by geometrically shrinking steps.
fn search_sigma(
    primary: &[Bead],
    start: f64,
    target: std::ops::RangeInclusive<usize>,
) -> Result<f64, Error> {
    let (mut sigma, mut factor) = (start, 2.0_f64);
    for _ in 0..9 {
        let size = Filling::new(primary, sigma)?.shell().len();
        if target.contains(&size) {
            return Ok(sigma);
        }
        factor = factor.powf(0.66);
        sigma = if size > *target.end() {
            sigma * factor
        } else {
            sigma / factor
        };
    }
    Err(Error::SigmaSearchFailed)
}

#[cfg(test)]
mod tests {
    use super::*;

    const ANGSTROM: f64 = 1e-10;

    fn shell_sizes(centres: &[[f64; 3]], radius: f64, sigmas: &[f64]) -> Vec<usize> {
        let primary: Vec<Bead> = centres
            .iter()
            .map(|c| Bead {
                position: c.map(|x| x * ANGSTROM),
                radius: radius * ANGSTROM,
            })
            .collect();
        sigmas
            .iter()
            .map(|s| Filling::new(&primary, s * ANGSTROM).unwrap().shell().len())
            .collect()
    }

    // Expected counts: "Number of minibeads" in tests/fixtures/oracle/*_shell/run.log.
    #[test]
    fn sphere_shell_matches_original() {
        assert_eq!(
            shell_sizes(&[[0.0; 3]], 10.0, &[2.0, 1.5, 1.0]),
            [71, 136, 346]
        );
    }

    #[test]
    fn dimer_shell_matches_original() {
        let dimer = [[0.0, 0.0, 0.0], [15.0, 0.0, 0.0]];
        assert_eq!(shell_sizes(&dimer, 10.0, &[2.5, 2.0, 1.5]), [74, 131, 246]);
    }

    // Expected: tests/fixtures/lysozyme48-2-run.log ("between 0.97 and 2.17 Angs", sizes).
    #[test]
    fn automatic_sigmas_for_lysozyme_match_original() {
        let text = std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/fixtures/6lyz.pdb"
        ))
        .unwrap();
        let structure = crate::Structure::from_pdb(&text).unwrap();
        let primary = crate::primary::residue_beads(
            &structure,
            4.8 * ANGSTROM,
            &crate::constants::Policy::from(crate::Conventions::Hydropro2011),
        );

        let sigmas = automatic_sigmas(&primary).unwrap();

        let in_angstrom: Vec<f64> = sigmas
            .iter()
            .map(|s| (s / ANGSTROM * 100.0).round() / 100.0)
            .collect();
        assert_eq!(in_angstrom, [2.17, 1.93, 1.69, 1.45, 1.21, 0.97]);
        let sizes: Vec<usize> = sigmas
            .iter()
            .map(|&s| Filling::new(&primary, s).unwrap().shell().len())
            .collect();
        assert_eq!(sizes, [279, 398, 535, 781, 1117, 1814]);
    }
}
