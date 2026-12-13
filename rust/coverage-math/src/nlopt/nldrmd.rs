// Copyright (c) 2007-2012 Massachusetts Institute of Technology
// See LICENSE-NLopt for details.

use std::{cmp::Ordering, fmt};

use super::{options::nlopt_set_default_initial_step, stop::*};

const ALPHA: f64 = 1.0;
const BETA: f64 = 0.5;
const GAMM: f64 = 2.0;
const DELTA: f64 = 0.5;

pub struct NelderMead<const N: usize> {
    pub lb: [f64; N],
    pub ub: [f64; N],
    pub xstep: Option<[f64; N]>,
    pub minf_max: f64,
    pub maxeval: usize,
    pub ftol_rel: f64,
    pub ftol_abs: f64,
    pub xtol_rel: f64,
    pub xtol_abs: [f64; N],
}

impl<const N: usize> Default for NelderMead<N> {
    fn default() -> Self {
        Self {
            lb: [f64::NEG_INFINITY; N],
            ub: [f64::INFINITY; N],
            xstep: None,
            minf_max: f64::NEG_INFINITY,
            maxeval: 0,
            ftol_rel: 0.0,
            ftol_abs: 0.0,
            xtol_rel: 0.0,
            xtol_abs: [0.0; N],
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Termination {
    Success,
    StopValueReached,
    FtolReached,
    XtolReached,
    MaxevalReached,
}

#[derive(Clone, Copy, Debug)]
pub struct Outcome {
    pub value: f64,
    pub evaluations: usize,
    pub termination: Termination,
}

#[derive(Debug)]
pub enum OptimizeError<E> {
    InvalidBounds,
    DegenerateSimplex,
    Objective(E),
}

impl<E: fmt::Display> fmt::Display for OptimizeError<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidBounds => f.write_str("initial point lies outside the Nelder-Mead bounds"),
            Self::DegenerateSimplex => f.write_str("Nelder-Mead could not initialize the simplex"),
            Self::Objective(error) => error.fmt(f),
        }
    }
}

impl<E: std::error::Error + 'static> std::error::Error for OptimizeError<E> {}

#[derive(Clone, Copy)]
struct Vertex<const N: usize> {
    coords: [f64; N],
    value: f64,
}

fn simplex_compare<const N: usize>(vertices: &[Vertex<N>], a: usize, b: usize) -> Ordering {
    if vertices[a].value < vertices[b].value {
        Ordering::Less
    } else if vertices[a].value > vertices[b].value {
        Ordering::Greater
    } else {
        // The native tie-breaker compares addresses of slots in the simplex.
        a.cmp(&b)
    }
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-13 * (a.abs() + b.abs())
}

fn reflectpt<const N: usize>(
    c: &[f64; N],
    scale: f64,
    xold: &[f64; N],
    options: &NelderMead<N>,
) -> Option<[f64; N]> {
    let (mut equalc, mut equalold) = (true, true);
    let xnew = std::array::from_fn(|i| {
        let mut newx = c[i] + scale * (c[i] - xold[i]);
        if newx < options.lb[i] {
            newx = options.lb[i];
        }
        if newx > options.ub[i] {
            newx = options.ub[i];
        }
        equalc = equalc && close(newx, c[i]);
        equalold = equalold && close(newx, xold[i]);
        newx
    });
    (!(equalc || equalold)).then_some(xnew)
}

struct Search<'a, const N: usize, F> {
    options: &'a NelderMead<N>,
    objective: F,
    x: &'a mut [f64; N],
    minf: f64,
    nevals: usize,
}

impl<const N: usize, E, F: FnMut(&[f64; N]) -> Result<f64, E>> Search<'_, N, F> {
    /// CHECK_EVAL from the native solver.
    fn check_eval(
        &mut self,
        coords: &[f64; N],
    ) -> Result<(f64, Option<Termination>), OptimizeError<E>> {
        let value = (self.objective)(coords).map_err(OptimizeError::Objective)?;
        self.nevals += 1;
        if self.nevals == 1 || value <= self.minf {
            self.minf = value;
            *self.x = *coords;
            if self.minf < self.options.minf_max {
                return Ok((value, Some(Termination::StopValueReached)));
            }
        }
        if nlopt_stop_evals(self.options.maxeval, self.nevals) {
            return Ok((value, Some(Termination::MaxevalReached)));
        }
        Ok((value, None))
    }
}

/// Minimizes an objective using the Nelder–Mead routine in SPAdes' pinned NLopt.
/// Returning an objective error stops the solver immediately.
pub fn nldrmd_minimize<const N: usize, E>(
    x: &mut [f64; N],
    options: &NelderMead<N>,
    objective: impl FnMut(&[f64; N]) -> Result<f64, E>,
) -> Result<Outcome, OptimizeError<E>> {
    if (0..N).any(|i| options.lb[i] > options.ub[i] || x[i] < options.lb[i] || x[i] > options.ub[i])
    {
        return Err(OptimizeError::InvalidBounds);
    }
    let first = *x;
    let mut search = Search {
        options,
        objective,
        x,
        minf: f64::INFINITY,
        nevals: 0,
    };
    let (value, stop) = search.check_eval(&first)?;
    let termination = if N == 0 {
        Termination::Success
    } else {
        match stop {
            Some(reason) => reason,
            None => {
                let xstep = options.xstep.unwrap_or_else(|| {
                    nlopt_set_default_initial_step(&first, &options.lb, &options.ub)
                });
                nldrmd_minimize_internal(
                    &mut search,
                    Vertex {
                        coords: first,
                        value,
                    },
                    &xstep,
                )?
            }
        }
    };
    Ok(Outcome {
        value: search.minf,
        evaluations: search.nevals,
        termination,
    })
}

fn nldrmd_minimize_internal<const N: usize, E>(
    search: &mut Search<'_, N, impl FnMut(&[f64; N]) -> Result<f64, E>>,
    first: Vertex<N>,
    xstep: &[f64; N],
) -> Result<Termination, OptimizeError<E>> {
    // The original uses a red-black tree ordered by objective and slot address.
    // Keep an ordered set of slot indices for SPAdes' six-dimensional simplex.
    let mut points = Vec::with_capacity(N + 1);
    points.push(first);
    let options = search.options;
    let ninv = 1.0 / N as f64;

    macro_rules! evaluate {
        ($point:expr) => {{
            let (value, stop) = search.check_eval($point)?;
            if let Some(reason) = stop {
                return Ok(reason);
            }
            value
        }};
    }

    for i in 0..N {
        // NLopt copies the current best coordinates before adding each vertex.
        let mut pt = *search.x;
        pt[i] += xstep[i];
        if pt[i] > options.ub[i] {
            pt[i] = if options.ub[i] - search.x[i] > xstep[i].abs() * 0.1 {
                options.ub[i]
            } else {
                search.x[i] - xstep[i].abs()
            };
        }
        if pt[i] < options.lb[i] {
            if search.x[i] - options.lb[i] > xstep[i].abs() * 0.1 {
                pt[i] = options.lb[i];
            } else {
                pt[i] = search.x[i] + xstep[i].abs();
                if pt[i] > options.ub[i] {
                    let bound = if options.ub[i] - search.x[i] > search.x[i] - options.lb[i] {
                        options.ub[i]
                    } else {
                        options.lb[i]
                    };
                    pt[i] = 0.5 * (bound + search.x[i]);
                }
            }
        }
        if close(pt[i], search.x[i]) {
            return Err(OptimizeError::DegenerateSimplex);
        }
        let value = evaluate!(&pt);
        points.push(Vertex { coords: pt, value });
    }

    let mut order: Vec<_> = (0..=N).collect();
    loop {
        // Insertion sort also keeps the usual case (only the high vertex
        // changes) cheap without requiring a total ordering for NaN.
        for i in 1..=N {
            let slot = order[i];
            let mut j = i;
            while j > 0 && simplex_compare(&points, slot, order[j - 1]) == Ordering::Less {
                order[j] = order[j - 1];
                j -= 1;
            }
            order[j] = slot;
        }
        let low = order[0];
        let high = order[N];
        let fl = points[low].value;
        let fh = points[high].value;
        let xl = points[low].coords;
        let xh = points[high].coords;

        if nlopt_stop_ftol(options.ftol_rel, options.ftol_abs, fl, fh) {
            return Ok(Termination::FtolReached);
        }
        let mut c = [0.0; N];
        for (i, pt) in points.iter().enumerate() {
            if i != high {
                for (center, &coord) in c.iter_mut().zip(&pt.coords) {
                    *center += coord;
                }
            }
        }
        for center in &mut c {
            *center *= ninv;
        }
        let mut xcur = [0.0; N];
        for pt in &points {
            for j in 0..N {
                let dx = (pt.coords[j] - c[j]).abs();
                if dx > xcur[j] {
                    xcur[j] = dx;
                }
            }
        }
        for j in 0..N {
            xcur[j] += c[j];
        }
        if nlopt_stop_x(options.xtol_rel, &options.xtol_abs, &c, &xcur) {
            return Ok(Termination::XtolReached);
        }

        let Some(reflected) = reflectpt(&c, ALPHA, &xh, options) else {
            return Ok(Termination::XtolReached);
        };
        let fr = evaluate!(&reflected);
        if fr < fl {
            let Some(expanded) = reflectpt(&c, GAMM, &xh, options) else {
                return Ok(Termination::XtolReached);
            };
            let fe = evaluate!(&expanded);
            points[high] = if fe >= fr {
                Vertex {
                    coords: reflected,
                    value: fr,
                }
            } else {
                Vertex {
                    coords: expanded,
                    value: fe,
                }
            };
        } else if fr < points[order[N - 1]].value {
            points[high] = Vertex {
                coords: reflected,
                value: fr,
            };
        } else {
            let scale = if fh <= fr { -BETA } else { BETA };
            let Some(contracted) = reflectpt(&c, scale, &xh, options) else {
                return Ok(Termination::XtolReached);
            };
            let fc = evaluate!(&contracted);
            if fc < fr && fc < fh {
                points[high] = Vertex {
                    coords: contracted,
                    value: fc,
                };
            } else {
                for (i, pt) in points.iter_mut().enumerate() {
                    if i != low {
                        let Some(shrunk) = reflectpt(&xl, -DELTA, &pt.coords, options) else {
                            return Ok(Termination::XtolReached);
                        };
                        *pt = Vertex {
                            coords: shrunk,
                            value: evaluate!(&shrunk),
                        };
                    }
                }
                order.iter_mut().enumerate().for_each(|(i, slot)| *slot = i);
            }
        }
    }
}
