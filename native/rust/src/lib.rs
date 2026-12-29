// SPDX-License-Identifier: GPL-3.0-only
//! Compose independently owned total-strain and finite-arm response models.
use et_instrument_kernels::{self as instrument, Geometry, Matrix, SkyTuple};
use gw_cosmology_kernels::{self as cosmology, PhaseTransition};
use std::mem::size_of;
pub mod noise;

#[derive(Debug)]
pub enum Error { Domain, Budget, Range, Response(instrument::Error), Spectrum(cosmology::Error) }

#[derive(Clone,Copy)]
pub enum Source<'a> {
    Tabulated { omega: &'a [f64], hubble_s_inv: f64 },
    PhaseTransition(PhaseTransition),
}

#[derive(Clone,Copy)]
pub struct Bin {
    pub omega: f64,
    pub total_strain_psd: f64,
    pub response: Matrix,
    pub csd: Matrix,
}

/// The output and a same-size serialized representation must fit the byte
/// budget. Input arrays, caller-owned allocations and thread stacks are separate.
/// An intermediate response and source grid are smaller than the serialized output.
pub fn project(geometry:&Geometry, f:&[f64], sky:&[SkyTuple], source:Source<'_>,
               null_basis:bool,workers:usize,max_output_bytes:usize)->Result<Vec<Bin>,Error>{
    if f.is_empty() || f.iter().any(|&v|!v.is_finite()||v<=0.0)
        || f.windows(2).any(|p|p[1]<=p[0]) || workers==0 || workers>32{
        return Err(Error::Domain);
    }
    let bytes=f.len().checked_mul(size_of::<Bin>()).and_then(|v|v.checked_mul(2)).ok_or(Error::Budget)?;
    if bytes>max_output_bytes{return Err(Error::Budget);}
    let spectra=match source{
        Source::Tabulated{omega,hubble_s_inv}=>{
            if omega.len()!=f.len(){return Err(Error::Domain);}
            let mut s=Vec::new();
            s.try_reserve_exact(f.len()).map_err(|_|Error::Budget)?;
            for (&hz,&om) in f.iter().zip(omega){
                s.push((om,cosmology::omega_to_strain(hz,om,hubble_s_inv).map_err(Error::Spectrum)?));
            }
            s
        },
        Source::PhaseTransition(model)=>cosmology::phase_transition_grid(f,model,workers).map_err(Error::Spectrum)?
    };
    let response=instrument::isotropic(geometry,f,sky,null_basis,workers,max_output_bytes).map_err(Error::Response)?;
    let mut result=Vec::new();
    result.try_reserve_exact(f.len()).map_err(|_|Error::Budget)?;
    for (r,(omega,sh)) in response.into_iter().zip(spectra){
        let csd=if sh==0.0 {[[[0.0;2];3];3]} else {r.map(|row|row.map(|pair|pair.map(|x|x*sh)))};
        if !csd.iter().flatten().flatten().all(|x|x.is_finite()){return Err(Error::Range);}
        result.push(Bin{omega,total_strain_psd:sh,response:r,csd});
    }
    Ok(result)
}

#[cfg(test)]
mod tests{
    use super::*;
    #[test]
    fn zero_signal_positive_grid_and_native_composition(){
        let g=Geometry::new([[[0.,0.,0.],[10000.,0.,0.],[0.,10000.,0.]];3]).unwrap();
        let k=[0.,0.,1.];let u=[1.,0.,0.];let v=[0.,1.,0.];
        let sky=[(k,u,v,4.*std::f64::consts::PI)];
        let f=[1.,100.];let source=Source::Tabulated{omega:&[0.,1e-8],hubble_s_inv:2.2e-18};
        let r=project(&g,&f,&sky,source,false,2,10000).unwrap();
        assert_eq!(r[0].csd,[[[0.;2];3];3]);
        assert!(r[1].csd[0][0][0]>0.);
        assert_eq!(r[1].csd[0][0][0],r[1].response[0][0][0]*r[1].total_strain_psd);
        assert!(project(&g,&[0.,100.],&sky,source,false,1,10000).is_err());
        assert!(project(&g,&f,&sky,source,false,1,1).is_err());
    }
}
