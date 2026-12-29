// SPDX-License-Identifier: GPL-3.0-only
use et_cosmology_kernels::{project,Bin,Source};
use et_instrument_kernels::{Geometry,Positions,SkyTuple,Pair};
use gw_cosmology_kernels::PhaseTransition;
use pyo3::{exceptions::PyValueError,prelude::*,types::PyBytes};

fn encoded<'py>(py:Python<'py>,bins:Vec<Bin>)->PyResult<Bound<'py,PyBytes>>{
    // One f64 Omega, one f64 S_h, 9 pairs of R and 9 pairs of C: 38 f64 per bin.
    PyBytes::new_with(py,bins.len()*304,|out|{
        for (row,b) in out.chunks_exact_mut(304).zip(bins){
            let data=[b.omega,b.total_strain_psd].into_iter()
                .chain(b.response.into_iter().flatten().flatten())
                .chain(b.csd.into_iter().flatten().flatten());
            for (dst,value) in row.chunks_exact_mut(8).zip(data){dst.copy_from_slice(&value.to_le_bytes());}
        }
        Ok(())
    })
}

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn project_omega<'py>(py:Python<'py>,positions:Positions,frequencies:Vec<f64>,sky:Vec<SkyTuple>,
    omega:Vec<f64>,hubble_s_inv:f64,null_basis:bool,workers:usize,max_output_bytes:usize)
    ->PyResult<Bound<'py,PyBytes>>{
    let g=Geometry::new(positions).map_err(|e|PyValueError::new_err(format!("ET geometry: {e:?}")))?;
    let r=py.allow_threads(||project(&g,&frequencies,&sky,Source::Tabulated{omega:&omega,hubble_s_inv},
        null_basis,workers,max_output_bytes)).map_err(|e|PyValueError::new_err(format!("ET cosmology: {e:?}")))?;
    encoded(py,r)
}

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn project_phase_transition<'py>(py:Python<'py>,positions:Positions,frequencies:Vec<f64>,sky:Vec<SkyTuple>,
    peak_hz:f64,omega_peak:f64,break_ratio:f64,intermediate_slope:f64,hubble_s_inv:f64,
    null_basis:bool,workers:usize,max_output_bytes:usize)->PyResult<Bound<'py,PyBytes>>{
    let g=Geometry::new(positions).map_err(|e|PyValueError::new_err(format!("ET geometry: {e:?}")))?;
    let source=Source::PhaseTransition(PhaseTransition{peak_hz,omega_peak,break_ratio,intermediate_slope,hubble_s_inv});
    let r=py.allow_threads(||project(&g,&frequencies,&sky,source,null_basis,workers,max_output_bytes))
        .map_err(|e|PyValueError::new_err(format!("ET cosmology: {e:?}")))?;
    encoded(py,r)
}

fn packed_pairs<'py>(py:Python<'py>, size:usize, values:impl Iterator<Item=Pair>)
    -> PyResult<Bound<'py,PyBytes>> {
    PyBytes::new_with(py,size,|out|{
        for (dst,value) in out.chunks_exact_mut(16).zip(values) {
            dst[..8].copy_from_slice(&value[0].to_le_bytes());
            dst[8..].copy_from_slice(&value[1].to_le_bytes());
        }
        Ok(())
    })
}

#[pyfunction]
fn noise_covariance<'py>(py:Python<'py>, factor:&Bound<'_,PyBytes>,
    n:usize,q:usize,limit:usize)->PyResult<Bound<'py,PyBytes>> {
    let bytes=factor.as_bytes();
    let r=py.allow_threads(||et_cosmology_kernels::noise::covariance(bytes,n,q,limit))
        .map_err(|e|PyValueError::new_err(format!("ET noise covariance: {e:?}")))?;
    packed_pairs(py,r.len()*144,r.into_iter().flatten().flatten())
}

#[pyfunction]
fn project_noise<'py>(py:Python<'py>,factor:&Bound<'_,PyBytes>,latent:&Bound<'_,PyBytes>,
    n:usize,q:usize,limit:usize)->PyResult<Bound<'py,PyBytes>> {
    let (a,z)=(factor.as_bytes(),latent.as_bytes());
    let r=py.allow_threads(||et_cosmology_kernels::noise::project(a,z,n,q,limit))
        .map_err(|e|PyValueError::new_err(format!("ET noise projection: {e:?}")))?;
    packed_pairs(py,r.len()*48,r.into_iter().flatten())
}

#[pymodule]
fn et_cosmology_native(m:&Bound<'_,PyModule>)->PyResult<()>{
    m.add_function(wrap_pyfunction!(project_omega,m)?)?;
    m.add_function(wrap_pyfunction!(project_phase_transition,m)?)?;
    m.add_function(wrap_pyfunction!(noise_covariance,m)?)?;
    m.add_function(wrap_pyfunction!(project_noise,m)?)?;
    Ok(())
}
