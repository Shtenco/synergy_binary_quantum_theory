"""Gauss-projected regular coherent intertwiners; not full BQG dynamics."""
import json
import numpy as np
from numpy.polynomial.legendre import leggauss
from pathlib import Path
NORM=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],float)/np.sqrt(3)
EPS=np.zeros((3,3,3),int)
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
    EPS[i,j,k]=1; EPS[i,k,j]=-1
PERMS=np.argwhere(EPS!=0)
def quadrature(order):
    x,wx=leggauss(order)
    theta=(x+1)*np.pi/4
    wt=wx*np.pi/4*np.sin(theta)**2*4/np.pi
    phi=np.arange(2*order)*np.pi/order
    axis=np.stack([np.sqrt(1-x[:,None]**2)*np.cos(phi)[None,:],np.sqrt(1-x[:,None]**2)*np.sin(phi)[None,:],np.broadcast_to(x[:,None],(order,2*order))],axis=-1).reshape(-1,3)
    w=np.repeat(np.cos(theta),len(axis))
    v=(np.sin(theta)[:,None,None]*axis[None,:,:]).reshape(-1,3)
    weights=(wt[:,None]*np.repeat(wx/2,2*order)[None,:]/(2*order)).ravel()
    z=w[:,None]-1j*(v@NORM.T)
    r=(w[:,None,None]*NORM[None,:,:]-1j*v[:,None,:]+np.cross(v[:,None,:],NORM[None,:,:]))/z[:,:,None]
    return weights,z,r
def run(order,ns):
    weights,z,r=quadrature(order)
    out=[]
    for n in ns:
        j=n/2
        W=weights*np.prod(z,axis=1)**n
        norm=W.sum()
        R=r[:,:3,:]
        D=np.linalg.det(R)
        M=(1-1/n)*R[:,:,:,None]*R[:,:,None,:]+(np.eye(3)[None,None,:,:]+1j*np.einsum('abc,qfc->qfab',EPS,R))/n
        V2=np.zeros(len(W),complex)
        for a,b,c in PERMS:
            for d,e,f in PERMS:
                V2+=EPS[a,b,c]*EPS[d,e,f]*M[:,0,a,d]*M[:,1,b,e]*M[:,2,c,f]
        t=(W*D).sum()/norm
        t2=(W*V2).sum()/norm
        q12=(W*np.sum(R[:,0,:]*R[:,1,:],axis=1)).sum()/norm
        q13=(W*np.sum(R[:,0,:]*R[:,2,:],axis=1)).sum()/norm
        q23=(W*np.sum(R[:,1,:]*R[:,2,:],axis=1)).sum()/norm
        expected_q=-(1+1/j)/3
        detq=16/27*(1+1/j)**3
        out.append(dict(n=n,j=j,norm=float(norm.real),norm_imag=float(abs(norm.imag)),T_over_j3=float(t.real),T2_over_j6=float(t2.real),relative_defect=float(1-t2.real/detq),relative_volume_variance=float((t2.real-t.real**2)/max(t.real**2,1e-30)),max_imag=float(max(abs(t.imag),abs(t2.imag),abs(q12.imag),abs(q13.imag),abs(q23.imag))),q_error=float(max(abs(q12-expected_q),abs(q13-expected_q),abs(q23-expected_q)))))
    return out
if __name__=='__main__':
    ns=[1,2,4,8,16,32,64,128,256]
    low=run(36,ns); high=run(48,ns)
    err=max(abs(a[k]-b[k]) for a,b in zip(low,high) for k in ('T_over_j3','T2_over_j6','relative_defect','relative_volume_variance'))
    assert abs(high[0]['relative_defect']-.25)<1e-10
    assert abs(high[0]['T2_over_j6']-12)<1e-10
    assert max(x['q_error'] for x in high)<1e-8
    assert max(x['max_imag'] for x in high)<1e-8
    assert err<1e-6,err
    assert abs(high[-1]['relative_defect'])<.02
    assert abs(high[-1]['T_over_j3']-np.linalg.det(NORM[:3]))<.02
    result=dict(scope='Selected Gauss-projected coherent-intertwiner family; quadrature comparison not a certified interval bound or physical dynamics.',orders=[36,48],max_quadrature_difference=err,rows=high)
    print(json.dumps(result,indent=2)); Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
