// Boost.Math 1.84, tools/toms748_solve.hpp, positive-root specialization.
// Copyright John Maddock 2006.
// Distributed under the Boost Software License, Version 1.0.

const MAX_ROOT_ITERATIONS: usize = 200;

#[derive(Clone, Copy)]
struct Point {
    x: f64,
    y: f64,
}

pub(super) fn bracket_and_solve_root(f: impl Fn(f64) -> f64, guess: f64, mut factor: f64) -> f64 {
    let point = |x| Point { x, y: f(x) };
    let mut a = point(guess);
    let mut b = a;
    let mut count = 1;
    let mut step = 32;
    if a.y == 0.0 {
        return a.x;
    }

    // Both inverses call this with a positive guess and a decreasing function.
    let right = a.y > 0.0;
    while a.y.is_sign_positive() == b.y.is_sign_positive() && a.y != 0.0 && b.y != 0.0 {
        if a.x < f64::MIN_POSITIVE {
            return a.x / 2.0;
        }
        if count == MAX_ROOT_ITERATIONS || !a.y.is_finite() || !b.y.is_finite() {
            return f64::NAN;
        }
        if (count + 1) % step == 0 {
            factor *= 2.0;
            if step > 1 {
                step /= 2;
            }
        }
        if right {
            a = b;
            b = point(b.x * factor);
        } else {
            b = a;
            a = point(a.x / factor);
        }
        count += 1;
    }
    if !a.y.is_finite() || !b.y.is_finite() {
        return f64::NAN;
    }
    let mut bracket = Bracket { a, b, d: a };
    toms748_solve(&point, &mut bracket, count)
}

struct Bracket {
    a: Point,
    b: Point,
    d: Point,
}

impl Bracket {
    fn done(&self) -> bool {
        self.a.y == 0.0 || self.b.y == 0.0 || self.width() <= 4.0 * f64::EPSILON * self.a.x
    }

    fn width(&self) -> f64 {
        self.b.x - self.a.x
    }

    fn update(&mut self, f: &impl Fn(f64) -> Point, mut c: f64) -> Option<()> {
        let tol = f64::EPSILON * 2.0;
        let (a, b) = (self.a, self.b);
        if self.width() < 2.0 * tol * a.x || !c.is_finite() {
            c = a.x + self.width() / 2.0;
        } else if c <= a.x + a.x * tol {
            c = a.x + a.x * tol;
        } else if c >= b.x - b.x * tol {
            c = b.x - b.x * tol;
        }

        let c = f(c);
        if !c.y.is_finite() {
            return None;
        }
        if c.y == 0.0 {
            self.a = c;
            self.b = c;
        } else if a.y.is_sign_positive() != c.y.is_sign_positive() {
            self.d = b;
            self.b = c;
        } else {
            self.d = a;
            self.a = c;
        }
        Some(())
    }

    fn secant_interpolate(&self) -> f64 {
        let (a, b) = (self.a, self.b);
        let c = a.x - (a.y / (b.y - a.y)) * self.width();
        let tolerance = 5.0 * f64::EPSILON;
        if c <= a.x + a.x * tolerance || c >= b.x - b.x * tolerance {
            (a.x + b.x) / 2.0
        } else {
            c
        }
    }

    fn quadratic_interpolate(&self, count: u32) -> f64 {
        let (a, b, d) = (self.a, self.b, self.d);
        let slope = safe_div(b.y - a.y, b.x - a.x, f64::MAX);
        let coeff = safe_div(d.y - b.y, d.x - b.x, f64::MAX);
        let coeff = safe_div(coeff - slope, d.x - a.x, 0.0);
        if coeff == 0.0 {
            return self.secant_interpolate();
        }
        let mut c = if coeff.is_sign_positive() == a.y.is_sign_positive() {
            a.x
        } else {
            b.x
        };
        for _ in 0..count {
            c -= safe_div(
                a.y + (slope + coeff * (c - b.x)) * (c - a.x),
                slope + coeff * (2.0 * c - a.x - b.x),
                1.0 + c - a.x,
            );
        }
        if c <= a.x || c >= b.x {
            self.secant_interpolate()
        } else {
            c
        }
    }

    fn cubic_interpolate(&self, e: Point, iterations: u32) -> f64 {
        let (a, b, d) = (self.a, self.b, self.d);
        let min_diff = f64::MIN_POSITIVE * 32.0;
        let differences = [
            a.y - b.y,
            a.y - d.y,
            a.y - e.y,
            b.y - d.y,
            b.y - e.y,
            d.y - e.y,
        ];
        if differences
            .into_iter()
            .any(|difference| difference.abs() < min_diff)
        {
            return self.quadratic_interpolate(iterations);
        }
        let q11 = (d.x - e.x) * d.y / (e.y - d.y);
        let q21 = (b.x - d.x) * b.y / (d.y - b.y);
        let q31 = (a.x - b.x) * a.y / (b.y - a.y);
        let d21 = (b.x - d.x) * d.y / (d.y - b.y);
        let d31 = (a.x - b.x) * b.y / (b.y - a.y);
        let q22 = (d21 - q11) * b.y / (e.y - b.y);
        let q32 = (d31 - q21) * a.y / (d.y - a.y);
        let d32 = (d31 - q21) * d.y / (d.y - a.y);
        let q33 = (d32 - q22) * a.y / (e.y - a.y);
        let c = q31 + q32 + q33 + a.x;
        if c <= a.x || c >= b.x {
            self.quadratic_interpolate(3)
        } else {
            c
        }
    }

    fn finish(&self) -> f64 {
        if self.a.y == 0.0 {
            self.a.x
        } else if self.b.y == 0.0 {
            self.b.x
        } else {
            (self.a.x + self.b.x) / 2.0
        }
    }
}

fn toms748_solve(f: &impl Fn(f64) -> Point, b: &mut Bracket, mut count: usize) -> f64 {
    let solve = || -> Option<f64> {
        if b.done() {
            return Some(b.finish());
        }
        b.update(f, b.secant_interpolate())?;
        count += 1;
        if count >= MAX_ROOT_ITERATIONS || b.done() {
            return Some(b.finish());
        }

        let mut e = b.d;
        b.update(f, b.quadratic_interpolate(2))?;
        count += 1;
        while count < MAX_ROOT_ITERATIONS && !b.done() {
            let width = b.width();

            let c = b.cubic_interpolate(e, 2);
            e = b.d;
            b.update(f, c)?;
            count += 1;
            if count >= MAX_ROOT_ITERATIONS || b.done() {
                break;
            }

            b.update(f, b.cubic_interpolate(e, 3))?;
            count += 1;
            if count >= MAX_ROOT_ITERATIONS || b.done() {
                break;
            }

            let u = if b.a.y.abs() < b.b.y.abs() { b.a } else { b.b };
            let mut c = u.x - 2.0 * (u.y / (b.b.y - b.a.y)) * b.width();
            if (c - u.x).abs() > b.width() / 2.0 {
                c = b.a.x + b.width() / 2.0;
            }
            e = b.d;
            b.update(f, c)?;
            count += 1;
            if count >= MAX_ROOT_ITERATIONS || b.done() {
                break;
            }

            if b.width() >= 0.5 * width {
                e = b.d;
                b.update(f, b.a.x + b.width() / 2.0)?;
                count += 1;
            }
        }
        (count < MAX_ROOT_ITERATIONS || b.done()).then(|| b.finish())
    };
    let mut solve = solve;
    solve().unwrap_or(f64::NAN)
}

fn safe_div(num: f64, denom: f64, fallback: f64) -> f64 {
    if denom.abs() < 1.0 && (denom * f64::MAX).abs() <= num.abs() {
        fallback
    } else {
        num / denom
    }
}
