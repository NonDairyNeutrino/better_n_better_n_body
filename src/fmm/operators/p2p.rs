//! P2P: the direct pull of near bodies on each other.

use std::array::from_fn;

use crate::shared::{Body, ORIGIN, Vec3, unit_pull};

/// Adds the mutual pull between two different groups of bodies.
///
/// Adds to `out_a[i]` the acceleration of `bodies_a[i]` caused by every body in
/// `bodies_b`, and to `out_b[j]` the acceleration of `bodies_b[j]` caused by every
/// body in `bodies_a`. This is plain direct summation (see [`crate::direct`]), with
/// no approximation.
///
/// Each pair is worked out once and used for both bodies (Newton's third law: the
/// two pulls are equal and opposite forces, so they differ only in sign and in the
/// mass of the body being pulled). That halves the work compared with summing each
/// group's pull from the other separately.
///
/// The groups must not share a body: a body at the same position as one in the
/// other group would give a non-finite pull. For one group against itself use
/// [`particle_within`].
///
/// # Panics
/// If `out_a` differs in length from `bodies_a`, or `out_b` from `bodies_b`.
pub fn particle_to_particle(
    bodies_a: &[&Body],
    bodies_b: &[&Body],
    out_a: &mut [Vec3],
    out_b: &mut [Vec3],
) {
    assert_eq!(bodies_a.len(), out_a.len());
    assert_eq!(bodies_b.len(), out_b.len());

    for i in 0..bodies_a.len() {
        let body_a: &Body = bodies_a[i];
        let mut on_a: Vec3 = ORIGIN;

        for j in 0..bodies_b.len() {
            let body_b: &Body = bodies_b[j];
            let pull: Vec3 = unit_pull(from_fn(|i| body_b.pos[i] - body_a.pos[i]));

            // on_a += body_b.mass * pull;
            for (oa, p) in on_a.iter_mut().zip(pull) {
                *oa += body_b.mass * p;
            }
            // out_b[j] -= body_a.mass * pull;
            for (ob, p) in out_b[j].iter_mut().zip(pull) {
                *ob -= body_a.mass * p;
            }
        }
        // out_a[i] += on_a;
        for (oai, oa) in out_a[i].iter_mut().zip(on_a) {
            *oai += oa;
        }
    }
}

/// Adds the mutual pull between every pair of bodies within one group.
///
/// Adds to `out[i]` the acceleration of `bodies[i]` caused by every other body in
/// `bodies`. Each unordered pair is visited once and updates both bodies, as in
/// [`particle_to_particle`]. A body never pulls on itself because the loop skips
/// `j == i` by index, not by position, so two distinct bodies at exactly the same
/// position would give a non-finite pull.
///
/// This is separate from [`particle_to_particle`] because that function would need
/// the same slice as both outputs, which Rust does not allow.
///
/// # Panics
/// If `out` differs in length from `bodies`.
pub fn particle_within(bodies: &[&Body], out: &mut [Vec3]) {
    assert_eq!(bodies.len(), out.len());

    for i in 0..bodies.len() {
        let a: &Body = bodies[i];
        let mut sum_on_a: Vec3 = ORIGIN;

        for j in (i + 1)..bodies.len() {
            let b: &Body = bodies[j];
            let sep: Vec3 = from_fn(|dim| b.pos[dim] - a.pos[dim]);
            let pull: Vec3 = unit_pull(sep);

            for (soa, p) in sum_on_a.iter_mut().zip(pull) {
                *soa += b.mass * p;
            }

            for (oj, p) in out[j].iter_mut().zip(pull) {
                *oj -= a.mass * p;
            }
        }
        for (oi, soa) in out[i].iter_mut().zip(sum_on_a) {
            *oi += soa;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        fmm::test_util::{bodies_around, pull_from},
        shared::{G, test_util::body_with},
    };

    /// `a` and `b` agree component by component to a relative 1e-12.
    fn same(a: Vec3, b: Vec3, what: &str) {
        for d in 0..3 {
            assert!(
                (a[d] - b[d]).abs() <= 1e-12 * (1.0 + b[d].abs()),
                "{what}: component {d}: got {}, want {}",
                a[d],
                b[d]
            );
        }
    }

    /// A mass 3 at distance 2 on the x-axis pulls with G * 3 / 4 toward itself.
    #[test]
    fn one_source_pulls_with_g_m_over_r_squared_toward_itself() {
        let target = body_with(1.0, 0.0, 0.0, 0.0);
        let source = body_with(3.0, 2.0, 0.0, 0.0);
        let mut out = [[0.0; 3]];
        particle_to_particle(&[&target], &[&source], &mut out);
        same(out[0], [G * 0.75, 0.0, 0.0], "pull on the target");
    }

    /// Mass 2 at (1, 2, 2), distance 3: the pull is G * 2 / 27 times (1, 2, 2).
    #[test]
    fn a_source_off_the_axes_pulls_along_the_line_to_it() {
        let target = body_with(1.0, 0.0, 0.0, 0.0);
        let source = body_with(2.0, 1.0, 2.0, 2.0);
        let mut out = [[0.0; 3]];
        particle_to_particle(&[&target], &[&source], &mut out);
        let k = G * 2.0 / 27.0;
        same(out[0], [k, 2.0 * k, 2.0 * k], "pull on the target");
    }

    /// Newton's third law: the force (mass times acceleration) one body feels
    /// from the other is equal and opposite.
    #[test]
    fn the_forces_between_two_bodies_are_equal_and_opposite() {
        let a = body_with(1.5, 0.3, -0.2, 0.9);
        let b = body_with(4.0, -1.1, 0.8, 0.1);
        let mut on_a = [[0.0; 3]];
        let mut on_b = [[0.0; 3]];
        particle_to_particle(&[&a], &[&b], &mut on_a);
        particle_to_particle(&[&b], &[&a], &mut on_b);
        let (fa, fb): (Vec3, Vec3) = (
            std::array::from_fn(|i| a.mass * on_a[0][i]),
            std::array::from_fn(|i| b.mass * on_b[0][i]),
        );
        assert!(
            fa.iter().any(|c| c.abs() > 1e-3),
            "forces too small to test"
        );
        same(
            fa,
            std::array::from_fn(|i| -fb[i]),
            "force on a vs force on b",
        );
    }

    /// With every body as both target and source, each body gets the sum of the
    /// pulls of all the others, written out with Newton's law.
    #[test]
    fn with_all_bodies_as_targets_and_sources_each_gets_the_pull_of_the_others() {
        let bodies = bodies_around([0.0; 3], 1.0, 12, 5);
        let all: Vec<&Body> = bodies.iter().collect();
        let mut out = vec![[0.0; 3]; all.len()];
        particle_to_particle(&all, &all, &mut out);
        for (i, target) in bodies.iter().enumerate() {
            let mut want = [0.0; 3];
            for (j, source) in bodies.iter().enumerate() {
                if i != j {
                    let pull = pull_from(target.pos, source);
                    for d in 0..3 {
                        want[d] += pull[d];
                    }
                }
            }
            same(out[i], want, &format!("body {i}"));
        }
        // each target gets its own pull, not a shared one
        assert!((out[0][0] - out[1][0]).abs() > 1e-6, "slots look identical");
    }

    /// A body that is both target and source must not pull on itself, which
    /// would be a division by zero.
    #[test]
    fn a_body_does_not_pull_on_itself() {
        let body = body_with(2.0, 0.4, 0.5, 0.6);
        let mut out = [[0.0; 3]];
        particle_to_particle(&[&body], &[&body], &mut out);
        assert_eq!(out[0], [0.0; 3]);
    }

    /// The result is added to what `out` already holds, since a leaf collects
    /// from several source leaves.
    #[test]
    fn the_pull_is_added_to_what_the_output_already_holds() {
        let target = body_with(1.0, 0.0, 0.0, 0.0);
        let source = body_with(3.0, 2.0, 0.0, 0.0);
        let mut out = [[1.0, 2.0, 3.0]];
        particle_to_particle(&[&target], &[&source], &mut out);
        same(out[0], [1.0 + G * 0.75, 2.0, 3.0], "accumulated");
    }

    /// Two calls with two source lists give the same as one call with both lists.
    #[test]
    fn pulls_from_two_source_lists_add_up_to_the_pull_from_both() {
        let bodies = bodies_around([0.0; 3], 1.0, 9, 8);
        let target = &bodies[0];
        let first: Vec<&Body> = bodies[1..5].iter().collect();
        let second: Vec<&Body> = bodies[5..].iter().collect();
        let both: Vec<&Body> = bodies[1..].iter().collect();
        let mut in_two = [[0.0; 3]];
        particle_to_particle(&[target], &first, &mut in_two);
        particle_to_particle(&[target], &second, &mut in_two);
        let mut in_one = [[0.0; 3]];
        particle_to_particle(&[target], &both, &mut in_one);
        same(in_two[0], in_one[0], "two calls vs one");
    }

    #[test]
    fn no_sources_leave_the_output_unchanged() {
        let target = body_with(1.0, 0.0, 0.0, 0.0);
        let mut out = [[0.5, -0.5, 2.0]];
        particle_to_particle(&[&target], &[], &mut out);
        assert_eq!(out[0], [0.5, -0.5, 2.0]);
    }

    #[test]
    #[should_panic(expected = "same length")]
    fn an_output_list_of_the_wrong_length_is_refused() {
        let a = body_with(1.0, 0.0, 0.0, 0.0);
        let b = body_with(1.0, 1.0, 0.0, 0.0);
        let mut out = [[0.0; 3]];
        particle_to_particle(&[&a, &b], &[&b], &mut out);
    }
}
