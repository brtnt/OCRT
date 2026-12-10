"""Positive fixed-node spectral reconstruction, using optical inputs alone."""
import numpy as np

# Optical design points, independent of wavelength, scene geometry and Stokes.
# The largest factor brackets the combined solar and viewing secants at 80°.
AIRMASSES=np.array([1.,1.5,2.,3.,4.,6.,8.,12.,16.])


def _optical_arrays(spec):
    ray=np.asarray(spec['tau_rayleigh'],dtype=float)
    total=np.asarray(spec['tau_total'],dtype=float)
    weight=np.asarray(spec['weight'],dtype=float)
    if (ray.ndim!=2 or total.shape!=ray.shape or weight.shape!=(len(ray),) or not len(ray)
            or not all(np.isfinite(v).all() for v in (ray,total,weight))
            or np.any(weight<=0.) or np.any(ray<0.) or np.any(total<ray-1.e-14)):
        raise ValueError('Expected one positive solar weight and a common nonnegative optical profile per sample.')
    return np.maximum(total-ray,0.),ray,weight/weight.sum()


def _g_bins(depth, mass, count):
    # Split the opacity-ranked axis at the nearest cumulative energy to j/N,
    # retaining at least one physical state on either side of every cut.
    order=np.argsort(depth,kind='stable')
    cdf=np.cumsum(mass[order])
    boundaries=[0]
    for j in range(1,count):
        cuts=np.arange(boundaries[-1]+1,len(depth)-(count-j)+1)
        boundaries.append(int(cuts[np.argmin(abs(cdf[cuts-1]-j/count))]))
    boundaries.append(len(depth))
    mapping=np.zeros((len(depth),count))
    ids=[]
    for j,(first,last) in enumerate(zip(boundaries,boundaries[1:])):
        members=order[first:last]
        trans=np.exp(-depth[members])
        mean=np.average(trans,weights=mass[members])
        ids.append(members[np.argmin(abs(trans-mean))])
        mapping[members,j]=1.
    return np.array(ids),mapping


def _features(gas,ray,mass):
    """Surface transmission and Rayleigh-weighted midpoint transmission through gas."""
    over=np.cumsum(gas[:,::-1],axis=1)[:,::-1]
    # Mid-shell optical depths assume uniform extinction within each shell.
    mid=over-.5*gas
    fraction=mass@ray
    if fraction.sum()<=0. or np.any(ray.sum(axis=1)<=0.):
        raise ValueError('Positive Rayleigh scattering is required for this FD transmission rule.')
    scale=ray.sum(axis=1)/fraction.sum()
    fraction=fraction/fraction.sum()
    ground=np.exp(-over[:,:1]*AIRMASSES[None,:])
    above=(np.exp(-mid[:,:,None]*AIRMASSES[None,None,:])
           *np.sqrt(fraction)[None,:,None]*scale[:,None,None])
    features=np.concatenate((ground,above.reshape(len(gas),-1)),axis=1)
    return features-features[0]


def _transmission(gas,ray,mass,count,preserve):
    # Greedily add the point with the largest energy-weighted optical
    # reconstruction residual. Every line is reconstructed on the nearest
    # segment between two actual optical profiles in transmission space.
    # The number of transported states is exactly count.
    f=_features(gas,ray,mass)
    norm=np.einsum('ij,ij->i',f,f)
    fixed=list(preserve)
    if not fixed:
        mean=mass@f
        first=int(np.argmin(norm-2*(f@mean)))
        fixed=[first]
    ids=[]
    distance=[]
    left=np.zeros(len(gas),dtype=int)
    right=left.copy()
    fraction=np.zeros(len(gas))
    best=np.full(len(gas),np.inf)
    chosen=np.zeros(len(gas),dtype=bool)
    for j in range(count):
        if j<len(fixed):
            idx=int(fixed[j])
        else:
            score=mass*best
            score[chosen]=-1.
            idx=int(np.argmax(score))
        chosen[idx]=True
        dist=np.maximum(norm+norm[idx]-2*(f@f[idx]),0.)
        if j==0:
            best=dist.copy()
        for i,old in enumerate(ids):
            separation=dist[old]
            if separation<=0.:
                continue
            projection=.5*(distance[i]+separation-dist)
            ratio=np.clip(projection/separation,0.,1.)
            error=np.maximum(distance[i]-2*ratio*projection+ratio**2*separation,0.)
            better=error<best
            best[better]=error[better]
            left[better]=i
            right[better]=j
            fraction[better]=ratio[better]
        ids.append(idx)
        distance.append(dist)
    mapping=np.zeros((len(gas),count))
    rows=np.arange(len(gas))
    mapping[rows,left]=1.-fraction
    mapping[rows,right]+=fraction
    # A representative reproduces its own absorption, wavelength and Stokes
    # even in the presence of optically indistinguishable spectra.
    mapping[ids,:]=0.
    mapping[ids,np.arange(count)]=1.
    return np.array(ids),mapping


def select_fixed(spec,count,*,rule='transmission',preserve_indices=(),return_mapping=False):
    """Return (indices, solar integration weights[, per-line reconstruction matrix]).

    All N representatives are actual supplied wavelength/layer profiles. The
    inputs contain no undersampled or reference radiances. A line's complete
    Stokes is reconstructed with the same nonnegative coefficients in I,Q,U.
    The original solar weights times the line reconstruction matrix give the
    representative band weights exactly. For the distinct RTSOS seven-point
    Double-K method the caller uses adaptive_selection / RTSOS reconstruction.
    """
    gas,ray,mass=_optical_arrays(spec)
    if isinstance(count,bool) or not isinstance(count,(int,np.integer)) or not 1<=count<=len(mass):
        raise ValueError(f'Choose an integer between 1 and the {len(mass)} distinct spectral samples.')
    fixed=np.asarray(preserve_indices)
    if fixed.size and (fixed.ndim!=1 or fixed.dtype.kind not in 'iu' or len(set(fixed))!=len(fixed)
                       or len(fixed)>count or np.any(fixed<0) or np.any(fixed>=len(mass))):
        raise ValueError('Preselected profiles must be distinct valid indices within the requested budget.')
    if rule=='g_bins':
        if len(fixed):
            raise ValueError('Preselected profiles can be retained by the transmission rule.')
        ids,mapping=_g_bins(gas.sum(axis=1),mass,count)
    elif rule=='transmission':
        ids,mapping=_transmission(gas,ray,mass,count,fixed)
    else:
        raise ValueError('Unknown fixed quadrature rule.')
    weights=mass@mapping
    if np.any(weights<=0.) or not np.isclose(weights.sum(),1.,rtol=0.,atol=2.e-12):
        raise ArithmeticError('Fixed reconstruction did not conserve solar spectral energy.')
    if return_mapping:
        return ids,weights,mapping
    return ids,weights
