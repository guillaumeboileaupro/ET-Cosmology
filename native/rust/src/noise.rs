// SPDX-License-Identifier: GPL-3.0-only
//! Three-channel calibrated ET noise-mode contraction (no new physical model).
use crate::Error;
use et_instrument_kernels::{Matrix, Pair};

fn read(bytes: &[u8]) -> Result<Pair, Error> {
    let v = [f64::from_le_bytes(bytes[..8].try_into().map_err(|_| Error::Domain)?),
             f64::from_le_bytes(bytes[8..16].try_into().map_err(|_| Error::Domain)?)];
    if v.iter().any(|x| !x.is_finite()) { return Err(Error::Range); }
    Ok(v)
}
fn add_product(out: &mut Pair, a: Pair, b: Pair) {
    out[0] += a[0]*b[0]-a[1]*b[1];
    out[1] += a[0]*b[1]+a[1]*b[0];
}
fn sizes(n: usize, q: usize) -> Result<(usize, usize, usize), Error> {
    if n == 0 || q == 0 { return Err(Error::Domain); }
    let stride = q.checked_mul(16).ok_or(Error::Budget)?;
    let latent = n.checked_mul(stride).ok_or(Error::Budget)?;
    let factors = latent.checked_mul(3).ok_or(Error::Budget)?;
    Ok((stride, latent, factors))
}
fn budget(inputs: usize, n: usize, output_per_bin: usize, limit: usize) -> Result<(), Error> {
    let required = n.checked_mul(output_per_bin).and_then(|v| v.checked_mul(2))
        .and_then(|v| v.checked_add(inputs)).ok_or(Error::Budget)?;
    if required > limit { return Err(Error::Budget); }
    Ok(())
}
/// Packed little-endian complex128 factor [frequency, detector, mode].
/// Return C=B B^H; preserve cross phase and exact Hermitian symmetry.
pub fn covariance(factor: &[u8], n: usize, q: usize, limit: usize) -> Result<Vec<Matrix>, Error> {
    let (stride, _, bytes) = sizes(n,q)?;
    if factor.len() != bytes { return Err(Error::Domain); }
    budget(bytes,n,144,limit)?;
    let mut out = Vec::new();
    out.try_reserve_exact(n).map_err(|_| Error::Budget)?;
    for row in factor.chunks_exact(3*stride) {
        let mut c = [[[0.;2];3];3];
        for i in 0..3 {
            for j in 0..=i {
                let mut value = [0.;2];
                for k in 0..q {
                    let a = read(&row[i*stride+k*16..][..16])?;
                    let b = read(&row[j*stride+k*16..][..16])?;
                    add_product(&mut value,a,[b[0],-b[1]]);
                }
                if value.iter().any(|x| !x.is_finite()) { return Err(Error::Range); }
                c[i][j] = value;
                c[j][i] = [value[0],-value[1]];
            }
        }
        out.push(c);
    }
    Ok(out)
}
/// Project independent proper-complex latent rFFT modes; no extra weights.
pub fn project(factor: &[u8], latent: &[u8], n: usize, q: usize, limit: usize)
    -> Result<Vec<[Pair;3]>, Error> {
    let (stride, latent_bytes, bytes) = sizes(n,q)?;
    if factor.len()!=bytes || latent.len()!=latent_bytes { return Err(Error::Domain); }
    budget(bytes.checked_add(latent_bytes).ok_or(Error::Budget)?,n,48,limit)?;
    let mut out = Vec::new();
    out.try_reserve_exact(n).map_err(|_| Error::Budget)?;
    for (row, z) in factor.chunks_exact(3*stride).zip(latent.chunks_exact(stride)) {
        let mut value = [[0.;2];3];
        for (couplings, v) in row.chunks_exact(stride).zip(&mut value) {
            for (a,b) in couplings.chunks_exact(16).zip(z.chunks_exact(16)) {
                add_product(v,read(a)?,read(b)?);
            }
            if v.iter().any(|x| !x.is_finite()) { return Err(Error::Range); }
        }
        out.push(value);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn pack(x: &[f64]) -> Vec<u8> { x.iter().flat_map(|x| x.to_le_bytes()).collect() }
    #[test]
    fn coherent_phase_and_budget() {
        let b=pack(&[1.,0.,0.,2.,-3.,0.]);
        let z=pack(&[2.,1.]);
        let c=covariance(&b,1,1,336).unwrap();
        assert_eq!(c[0][0][1],[0.,-2.]);
        assert_eq!(c[0][1][0],[0.,2.]);
        assert_eq!(c[0][2][2],[9.,0.]);
        assert_eq!(project(&b,&z,1,1,160).unwrap()[0],[[2.,1.],[-2.,4.],[-6.,-3.]]);
        assert!(covariance(&b,1,1,335).is_err());
        assert!(project(&b,&z,1,1,159).is_err());
        assert!(project(&b,&z[..15],1,1,160).is_err());
        assert!(covariance(&pack(&[f64::NAN;6]),1,1,336).is_err());
    }
}
