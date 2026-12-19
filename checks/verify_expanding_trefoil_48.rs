// Resolved 48^3 3+1D Expanding-Vacuum Faddeev-Hopf PDE verification:
//   n_tt + 3 H n_t = a(t)^(-2) P_n[ c2 * Delta n + kap * F_Faddeev(n) ]
// Tests whether the exact Sutcliffe Q_H = 7 (3,2) Trefoil Knot genuinely survives
// broadband noise & vacuum expansion (future -> present -> past) WITHOUT collapsing!

use std::f64::consts::PI;

const N: usize = 48;
const N2: usize = N * N;
const N3: usize = N * N * N;

#[inline(always)]
fn idx(x: usize, y: usize, z: usize) -> usize {
    (x * N + y) * N + z
}

#[derive(Clone, Copy)]
struct C64(f64, f64);
impl C64 {
    fn mul(self, o: C64) -> C64 { C64(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0) }
    fn add(self, o: C64) -> C64 { C64(self.0 + o.0, self.1 + o.1) }
    fn norm2(self) -> f64 { self.0 * self.0 + self.1 * self.1 }
    fn conj(self) -> C64 { C64(self.0, -self.1) }
}

fn init_field(kind: &str, r0: f64, noise_amp: f64) -> Vec<[f64; 3]> {
    let mut n = vec![[0.0, 0.0, 1.0]; N3];
    let half = (N as f64 - 1.0) * 0.5;
    let mut seed: u64 = 0x9E3779B97F4A7C15;
    let mut rnd = || -> f64 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((seed >> 11) as f64) / ((1u64 << 53) as f64) - 0.5
    };

    for x in 0..N {
        let rx = x as f64 - half;
        for y in 0..N {
            let ry = y as f64 - half;
            for z in 0..N {
                let rz = z as f64 - half;
                let r2 = rx * rx + ry * ry + rz * rz;
                let r = r2.sqrt();
                let denom = r2 + r0 * r0;
                let z1 = C64(2.0 * r0 * rx / denom, 2.0 * r0 * ry / denom);
                let z2 = C64((r2 - r0 * r0) / denom, 2.0 * r0 * rz / denom);

                let (w1, w2) = if kind == "trefoil_q7" {
                    // Exact Sutcliffe (3,2) Trefoil, Q_H = 2*2 + 1*3 = 7:
                    // W1 = c * Z1^2 * Z2, W2 = Z1^3 + Z2^2
                    let z1_2 = z1.mul(z1);
                    let z1_3 = z1_2.mul(z1);
                    let z2_2 = z2.mul(z2);
                    let w1_raw = z1_2.mul(z2);
                    (C64(1.8 * w1_raw.0, 1.8 * w1_raw.1), z1_3.add(z2_2))
                } else {
                    // Q_H = 2 Octave (1,2) unknotted Hopfion: W1 = Z1^2, W2 = Z2
                    (z1.mul(z1), z2)
                };

                let n2 = w1.norm2() + w2.norm2() + 1e-15;
                let prod = w1.conj().mul(w2);
                let mut nx = 2.0 * prod.0 / n2;
                let mut ny = 2.0 * prod.1 / n2;
                let mut nz = (w2.norm2() - w1.norm2()) / n2;

                let edge = ((half - 1.5 - r) / 3.0).clamp(0.0, 1.0);
                nx = nx * edge + noise_amp * edge * rnd();
                ny = ny * edge + noise_amp * edge * rnd();
                nz = 1.0 + edge * (nz - 1.0) + noise_amp * edge * rnd();
                let inv = 1.0 / (nx * nx + ny * ny + nz * nz).sqrt();
                n[idx(x, y, z)] = [nx * inv, ny * inv, nz * inv];
            }
        }
    }
    n
}

#[inline(always)]
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 { a[0]*b[0] + a[1]*b[1] + a[2]*b[2] }

fn compute_forces(n: &[[f64; 3]], f: &mut [[f64; 3]], c2: f64, kap: f64) -> (f64, f64) {
    for v in f.iter_mut() { *v = [0.0, 0.0, 0.0]; }
    let mut e2 = 0.0;
    // Links along x, y, z
    for x in 0..N {
        for y in 0..N {
            for z in 0..N {
                let p = idx(x, y, z);
                let a = n[p];
                if x + 1 < N {
                    let q = idx(x + 1, y, z); let b = n[q];
                    e2 += c2 * (1.0 - dot(a, b));
                    for k in 0..3 { f[p][k] += c2 * b[k]; f[q][k] += c2 * a[k]; }
                }
                if y + 1 < N {
                    let q = idx(x, y + 1, z); let b = n[q];
                    e2 += c2 * (1.0 - dot(a, b));
                    for k in 0..3 { f[p][k] += c2 * b[k]; f[q][k] += c2 * a[k]; }
                }
                if z + 1 < N {
                    let q = idx(x, y, z + 1); let b = n[q];
                    e2 += c2 * (1.0 - dot(a, b));
                    for k in 0..3 { f[p][k] += c2 * b[k]; f[q][k] += c2 * a[k]; }
                }
            }
        }
    }

    let mut e4 = 0.0;
    if kap > 0.0 {
        let kw = 0.25 * kap;
        let k2 = 2.0 * kw;
        let mut accum_plaq = |p00: usize, p10: usize, p01: usize, p11: usize| {
            let a = n[p00]; let b = n[p10]; let c = n[p01]; let d = n[p11];
            let cb = dot(a, b); let cl = dot(a, c);
            let cr = dot(b, d); let ct = dot(c, d);
            let cd1 = dot(b, c); let cd2 = dot(a, d);
            let ab = 2.0*(1.0-cb); let al = 2.0*(1.0-cl);
            let ar = 2.0*(1.0-cr); let at = 2.0*(1.0-ct);
            let c00 = 1.0 - cb - cl + cd1;
            let c10 = 1.0 - cb - cr + cd2;
            let c01 = 1.0 - ct - cl + cd2;
            let c11 = 1.0 - ct - cr + cd1;
            e4 += kw * ((ab*al - c00*c00) + (ab*ar - c10*c10) + (at*al - c01*c01) + (at*ar - c11*c11));

            let gb = k2 * ((al - c00) + (ar - c10));
            let gl = k2 * ((ab - c00) + (at - c01));
            let gr = k2 * ((ab - c10) + (at - c11));
            let gt = k2 * ((al - c01) + (ar - c11));
            let gd1 = k2 * (c00 + c11);
            let gd2 = k2 * (c10 + c01);
            for k in 0..3 {
                f[p00][k] += gb*b[k] + gl*c[k] + gd2*d[k];
                f[p10][k] += gb*a[k] + gr*d[k] + gd1*c[k];
                f[p01][k] += gl*a[k] + gt*d[k] + gd1*b[k];
                f[p11][k] += gr*b[k] + gt*c[k] + gd2*a[k];
            }
        };
        for x in 0..(N - 1) {
            for y in 0..(N - 1) {
                for z in 0..(N - 1) {
                    let p00 = idx(x, y, z);
                    accum_plaq(p00, idx(x+1,y,z), idx(x,y+1,z), idx(x+1,y+1,z));
                    accum_plaq(p00, idx(x,y+1,z), idx(x,y,z+1), idx(x,y+1,z+1));
                    accum_plaq(p00, idx(x,y,z+1), idx(x+1,y,z), idx(x+1,y,z+1));
                }
            }
        }
    }
    (e2, e4)
}

fn measure_core(n: &[[f64; 3]]) -> (usize, f64, f64, f64, f64) {
    let half = (N as f64 - 1.0) * 0.5;
    let mut core_cnt = 0usize;
    let mut min_nz = 1.0f64;
    let mut zs = Vec::new();
    let mut phis = Vec::new();
    let mut rs = Vec::new();
    for x in 1..(N-1) {
        let rx = x as f64 - half;
        for y in 1..(N-1) {
            let ry = y as f64 - half;
            for z in 1..(N-1) {
                let rz = z as f64 - half;
                let nz = n[idx(x, y, z)][2];
                if nz < min_nz { min_nz = nz; }
                if nz < -0.5 {
                    core_cnt += 1;
                    zs.push(rz);
                    phis.push(ry.atan2(rx));
                    rs.push((rx*rx + ry*ry).sqrt());
                }
            }
        }
    }
    if core_cnt < 10 { return (core_cnt, min_nz, 0.0, 0.0, 0.0); }
    let mean_z = zs.iter().sum::<f64>() / core_cnt as f64;
    let std_z = (zs.iter().map(|v| (v - mean_z).powi(2)).sum::<f64>() / core_cnt as f64).sqrt() + 1e-9;
    let mean_r = rs.iter().sum::<f64>() / core_cnt as f64;
    let std_r = (rs.iter().map(|v| (v - mean_r).powi(2)).sum::<f64>() / core_cnt as f64).sqrt() + 1e-9;
    let (mut c3, mut s3, mut r3c, mut r3s) = (0.0, 0.0, 0.0, 0.0);
    for i in 0..core_cnt {
        let a3 = 3.0 * phis[i];
        c3 += (zs[i] - mean_z) * a3.cos(); s3 += (zs[i] - mean_z) * a3.sin();
        r3c += (rs[i] - mean_r) * a3.cos(); r3s += (rs[i] - mean_r) * a3.sin();
    }
    let zm3 = (c3*c3 + s3*s3).sqrt() / (core_cnt as f64 * std_z);
    let rm3 = (r3c*r3c + r3s*r3s).sqrt() / (core_cnt as f64 * std_r);
    (core_cnt, min_nz, zm3, rm3, mean_r)
}

fn save_field(path: &str, n: &[[f64; 3]]) {
    use std::io::Write;
    let mut f = std::fs::File::create(path).unwrap();
    let mut buf = Vec::with_capacity(N3 * 3 * 8);
    for v in n {
        for &c in v { buf.extend_from_slice(&c.to_le_bytes()); }
    }
    f.write_all(&buf).unwrap();
}

fn run(kind: &str, kap: f64, steps: usize, save_out: Option<&str>) {
    let mut n = init_field(kind, 9.0, 0.20);
    let mut v = vec![[0.0; 3]; N3];
    let mut f = vec![[0.0; 3]; N3];
    let c2 = 0.20;
    let h_rate = 0.25;
    let dt = 0.032;
    println!("\n=== 48^3 EXPANDING FADDEEV-HOPF: {} (kap={:.1}, noise=0.20, H={:.2}) ===", kind, kap, h_rate);
    if let Some(p) = save_out { save_field(&format!("{}_init.bin", p), &n); }
    for s in 0..=steps {
        let t = s as f64 * dt;
        let a = 0.85 + 0.45 * (1.0 - (-h_rate * t).exp());
        let (e2, e4) = compute_forces(&n, &mut f, c2, kap);
        if s == 0 || s == 100 || s == 250 || s == 400 || s == steps {
            let (cc, mnz, zm3, rm3, mr) = measure_core(&n);
            println!("  s={:3} a={:.2} | E2={:7.1} kE4={:7.1} kE4/E2={:.2} Etot={:7.1} | core(nz<-.5)={:5} min_nz={:+.3} | m3_z={:.3} m3_r={:.3} <r>={:.2}",
                s, a, e2, e4, e4 / (e2 + 1e-9), e2 + e4, cc, mnz, zm3, rm3, mr);
        }
        if s == steps { break; }
        let inv_a2 = 1.0 / (a * a);
        let damp_den = 1.0 / (1.0 + 3.0 * h_rate * dt);
        for x in 1..(N-1) {
            for y in 1..(N-1) {
                for z in 1..(N-1) {
                    let p = idx(x, y, z);
                    let np = n[p];
                    let mut fp = [f[p][0]*inv_a2, f[p][1]*inv_a2, f[p][2]*inv_a2];
                    let fd = dot(fp, np);
                    fp[0] -= fd*np[0]; fp[1] -= fd*np[1]; fp[2] -= fd*np[2];
                    let mut vp = [
                        (v[p][0] + dt * fp[0]) * damp_den,
                        (v[p][1] + dt * fp[1]) * damp_den,
                        (v[p][2] + dt * fp[2]) * damp_den,
                    ];
                    let vd = dot(vp, np);
                    vp[0] -= vd*np[0]; vp[1] -= vd*np[1]; vp[2] -= vd*np[2];
                    let vn = dot(vp, vp).sqrt();
                    if vn > 2.5 { let sc = 2.5 / vn; vp[0]*=sc; vp[1]*=sc; vp[2]*=sc; }
                    let mut nn = [np[0] + dt*vp[0], np[1] + dt*vp[1], np[2] + dt*vp[2]];
                    let inv = 1.0 / dot(nn, nn).sqrt();
                    nn[0]*=inv; nn[1]*=inv; nn[2]*=inv;
                    let vd2 = dot(vp, nn);
                    vp[0] -= vd2*nn[0]; vp[1] -= vd2*nn[1]; vp[2] -= vd2*nn[2];
                    n[p] = nn; v[p] = vp;
                }
            }
        }
    }
    if let Some(p) = save_out { save_field(&format!("{}_final.bin", p), &n); }
}

fn main() {
    run("trefoil_q7", 3.5, 500, Some("trefoil48"));
    run("trefoil_q7", 0.0, 500, None);
    run("octave_q2", 3.5, 500, Some("octave48"));
}
