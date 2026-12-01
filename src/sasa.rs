//! Solvent accessible surface area using the Lee & Richards algorithm.
//!
//! Follows the implementation and default parameters of FreeSASA (<https://freesasa.github.io/>),
//! which is used by the Python version of LightDock.

use std::f64::consts::PI;

/// Radius of the solvent probe in Angstroms
const PROBE_RADIUS: f64 = 1.4;
/// Number of slices per atom
const SLICES: u32 = 20;

/// Length in radians of the circle which is not covered by any of the arcs
fn exposed_arc_length(arcs: &mut [(f64, f64)]) -> f64 {
    if arcs.is_empty() {
        return 2.0 * PI;
    }
    arcs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (mut exposed, mut end) = arcs[0];
    for &(arc_start, arc_end) in arcs[1..].iter() {
        if end < arc_start {
            exposed += arc_start - end;
        }
        end = end.max(arc_end);
    }
    exposed + 2.0 * PI - end
}

/// Calculates the accessible surface area of each atom, given its coordinates and radius
pub fn atom_areas(coordinates: &[[f64; 3]], radii: &[f64]) -> Vec<f64> {
    assert_eq!(coordinates.len(), radii.len());
    let radii: Vec<f64> = radii.iter().map(|r| r + PROBE_RADIUS).collect();
    let mut areas = Vec::with_capacity(coordinates.len());
    let mut arcs: Vec<(f64, f64)> = Vec::new();

    for (i, atom) in coordinates.iter().enumerate() {
        let radius = radii[i];
        // Neighbors as (distance in the XY plane, angle in the XY plane, Z, radius)
        let neighbors: Vec<(f64, f64, f64, f64)> = coordinates
            .iter()
            .enumerate()
            .filter_map(|(j, other)| {
                let dx = other[0] - atom[0];
                let dy = other[1] - atom[1];
                let dz = other[2] - atom[2];
                let cutoff = radius + radii[j];
                if i != j && dx * dx + dy * dy + dz * dz < cutoff * cutoff {
                    let distance = (dx * dx + dy * dy).sqrt();
                    Some((distance, dy.atan2(dx) + PI, other[2], radii[j]))
                } else {
                    None
                }
            })
            .collect();

        let thickness = 2.0 * radius / f64::from(SLICES);
        let mut z = atom[2] - radius - 0.5 * thickness;
        let mut area = 0.0;
        for _ in 0..SLICES {
            z += thickness;
            let dz = (atom[2] - z).abs();
            let slice_radius2 = radius * radius - dz * dz;
            if slice_radius2 <= 0.0 {
                continue;
            }
            let slice_radius = slice_radius2.sqrt();

            arcs.clear();
            let mut buried = false;
            for &(distance, angle, other_z, other_radius) in neighbors.iter() {
                let other_dz = (other_z - z).abs();
                if other_dz >= other_radius {
                    continue;
                }
                let other_radius2 = other_radius * other_radius - other_dz * other_dz;
                let other_slice_radius = other_radius2.sqrt();
                // Circles not in contact
                if distance >= slice_radius + other_slice_radius {
                    continue;
                }
                // Circle completely inside the neighbor
                if distance + slice_radius < other_slice_radius {
                    buried = true;
                    break;
                }
                // Neighbor completely inside the circle
                if distance + other_slice_radius < slice_radius {
                    continue;
                }
                let cosine = (slice_radius2 + distance * distance - other_radius2)
                    / (2.0 * slice_radius * distance);
                let half_arc = cosine.clamp(-1.0, 1.0).acos();
                let mut start = angle - half_arc;
                let mut end = angle + half_arc;
                if start < 0.0 {
                    start += 2.0 * PI;
                }
                if end > 2.0 * PI {
                    end -= 2.0 * PI;
                }
                if end < start {
                    arcs.push((0.0, end));
                    arcs.push((start, 2.0 * PI));
                } else {
                    arcs.push((start, end));
                }
            }
            if !buried {
                area += thickness * radius * exposed_arc_length(&mut arcs);
            }
        }
        areas.push(area);
    }
    areas
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sphere_area(radius: f64) -> f64 {
        4.0 * PI * (radius + PROBE_RADIUS).powi(2)
    }

    #[test]
    fn test_isolated_atoms_are_fully_exposed() {
        let areas = atom_areas(&[[0.0, 0.0, 0.0], [20.0, 0.0, 0.0]], &[1.7, 2.0]);

        assert!((areas[0] - sphere_area(1.7)).abs() < 1e-9);
        assert!((areas[1] - sphere_area(2.0)).abs() < 1e-9);
    }

    #[test]
    fn test_atom_inside_another_is_buried() {
        let areas = atom_areas(&[[0.0, 0.0, 0.0], [0.1, 0.0, 0.0]], &[1.0, 3.0]);

        assert_eq!(areas[0], 0.0);
        assert!((areas[1] - sphere_area(3.0)).abs() < 1e-9);
    }

    #[test]
    fn test_two_overlapping_atoms() {
        // Each sphere loses a cap of height radius - distance / 2
        let (radius, distance) = (1.6 + PROBE_RADIUS, 3.0);
        let exact = sphere_area(1.6) - 2.0 * PI * radius * (radius - distance / 2.0);

        let areas = atom_areas(&[[0.0, 0.0, 0.0], [distance, 0.0, 0.0]], &[1.6, 1.6]);

        for area in areas {
            assert!((area - exact).abs() / exact < 0.01, "{} {}", area, exact);
        }
    }
}
