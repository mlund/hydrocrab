// SPDX-License-Identifier: MIT OR Apache-2.0

//! Size and shape of a bead model: volume and radius of gyration of the union of spheres by
//! grid counting, and longest extent (`docs/re/volume_rg.md`).

use crate::{Bead, Error};
use nalgebra::Vector3;

/// Grid points aimed for; HYDROPRO's choice, accurate to about 1 %.
const TARGET_POINTS: f64 = 4000.0;
const MAX_REFINEMENTS: usize = 50;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Grid {
    /// Points at cell centres; `V = n h³`.
    CellCentres,
    /// HYDROPRO: points at cell corners from the box minimum, `V = n V_box / (n_x n_y n_z)`,
    /// spacing seeded with `x^0.333` in Å (quirk #1). Its scratch file isn't rewound between
    /// refinements, so R_g sees the first `n` points written over all passes (quirk #10).
    Hydropro2011,
}

impl Grid {
    /// A tenth of the radius of the summed bead volume.
    fn initial_spacing(self, sum_of_cubed_radii: f64) -> f64 {
        match self {
            Self::CellCentres => 0.1 * sum_of_cubed_radii.cbrt(),
            Self::Hydropro2011 => 0.1 * (sum_of_cubed_radii * 1e30).powf(0.333) * 1e-10,
        }
    }

    fn lattice(self, low: Vector3<f64>, high: Vector3<f64>, spacing: f64) -> Lattice {
        let span = high - low;
        match self {
            Self::CellCentres => Lattice {
                origin: low.add_scalar(0.5 * spacing),
                spacing,
                counts: span.map(|s| (s / spacing).ceil().max(1.0) as usize).into(),
                cell_volume: spacing.powi(3),
            },
            Self::Hydropro2011 => {
                let counts: [usize; 3] = span.map(|s| (s / spacing + 1.0) as usize).into();
                let points = counts.iter().product::<usize>().max(1) as f64;
                Lattice {
                    origin: low,
                    spacing,
                    counts,
                    cell_volume: span.product() / points,
                }
            }
        }
    }
}

pub struct Geometry {
    /// Volume of the union of beads (m³).
    pub volume: f64,
    /// Radius of gyration of that volume (m).
    pub radius_of_gyration: f64,
    /// Largest surface-to-surface extent (m).
    pub longest_distance: f64,
}

impl Geometry {
    pub fn of_beads(
        beads: &[Bead],
        grid: Grid,
        includes_single_beads: bool,
    ) -> Result<Self, Error> {
        let (volume, radius_of_gyration) = fill(beads, grid)?;
        Ok(Self {
            volume,
            radius_of_gyration,
            longest_distance: Self::longest_distance(beads, includes_single_beads),
        })
    }

    /// Largest surface-to-surface extent over pairs, and over single beads if asked.
    pub fn longest_distance(beads: &[Bead], includes_single_beads: bool) -> f64 {
        let skip = usize::from(!includes_single_beads);
        beads
            .iter()
            .enumerate()
            .flat_map(|(i, a)| {
                beads[i + skip..]
                    .iter()
                    .map(move |b| (a.centre() - b.centre()).norm() + a.radius + b.radius)
            })
            .fold(0.0, f64::max)
    }
}

/// `(volume, radius of gyration)` of the union of beads.
fn fill(beads: &[Bead], grid: Grid) -> Result<(f64, f64), Error> {
    let (low, high) = bounding_box(beads);
    let mut spacing = grid.initial_spacing(beads.iter().map(|b| b.radius.powi(3)).sum());
    let mut written = Vec::new(); // HYDROPRO's never-rewound scratch file
    let mut refinement = 0;
    loop {
        refinement += 1;
        let lattice = grid.lattice(low, high, spacing);
        let points = lattice.inside_points(beads);
        let count = points.len();
        if grid == Grid::Hydropro2011 {
            written.extend_from_slice(&points);
        }
        let accepted = (0.8 * TARGET_POINTS..=1.2 * TARGET_POINTS).contains(&(count as f64));
        if accepted {
            let gyration_points = match grid {
                Grid::CellCentres => &points[..],
                Grid::Hydropro2011 => written.get(..count).unwrap_or(&points),
            };
            return Ok((
                count as f64 * lattice.cell_volume,
                radius_of_gyration(gyration_points),
            ));
        }
        if refinement == MAX_REFINEMENTS {
            return Err(Error::VolumeNotConverged);
        }
        // Points scale as h⁻³; an empty grid (h far too coarse) halves h.
        spacing *= if count > 0 {
            (count as f64 / TARGET_POINTS).cbrt()
        } else {
            0.5
        };
    }
}

/// Point-mass radius of gyration.
pub fn radius_of_gyration(points: &[Vector3<f64>]) -> f64 {
    let n = points.len().max(1) as f64;
    let mean = points.iter().sum::<Vector3<f64>>() / n;
    (points
        .iter()
        .map(|p| (p - mean).norm_squared())
        .sum::<f64>()
        / n)
        .sqrt()
}

fn bounding_box(beads: &[Bead]) -> (Vector3<f64>, Vector3<f64>) {
    let start = (
        Vector3::repeat(f64::INFINITY),
        Vector3::repeat(f64::NEG_INFINITY),
    );
    beads.iter().fold(start, |(low, high), b| {
        let r = Vector3::repeat(b.radius);
        (low.inf(&(b.centre() - r)), high.sup(&(b.centre() + r)))
    })
}

struct Lattice {
    origin: Vector3<f64>,
    spacing: f64,
    counts: [usize; 3],
    cell_volume: f64,
}

impl Lattice {
    fn point(&self, index: [usize; 3]) -> Vector3<f64> {
        self.origin + Vector3::from(index.map(|i| i as f64)) * self.spacing
    }

    /// Index ranges of the points within `[low, high]` along each axis.
    fn box_indices(
        &self,
        low: Vector3<f64>,
        high: Vector3<f64>,
    ) -> impl Iterator<Item = [usize; 3]> {
        let range = |axis: usize| {
            let to_index = |x: f64| (x - self.origin[axis]) / self.spacing;
            let first = to_index(low[axis]).ceil().max(0.0) as usize;
            let last = to_index(high[axis])
                .floor()
                .min(self.counts[axis] as f64 - 1.0);
            first..(last + 1.0).max(0.0) as usize
        };
        let (xs, ys, zs) = (range(0), range(1), range(2));
        xs.flat_map(move |i| {
            let zs = zs.clone();
            ys.clone()
                .flat_map(move |j| zs.clone().map(move |k| [i, j, k]))
        })
    }

    /// Points strictly inside any bead, in HYDROPRO's write order (x outermost, z innermost).
    /// Each bead visits only its own bounding box, so memory follows the bead volume, not
    /// the (possibly sparse) model's box.
    fn inside_points(&self, beads: &[Bead]) -> Vec<Vector3<f64>> {
        let mut inside: Vec<[usize; 3]> = beads
            .iter()
            .flat_map(|bead| {
                let (centre, r2) = (bead.centre(), bead.radius.powi(2));
                let reach = Vector3::repeat(bead.radius);
                self.box_indices(centre - reach, centre + reach)
                    .filter(move |&index| (self.point(index) - centre).norm_squared() < r2)
            })
            .collect();
        inside.sort_unstable();
        inside.dedup();
        inside.into_iter().map(|index| self.point(index)).collect()
    }
}
