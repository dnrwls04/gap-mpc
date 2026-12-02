"""Optional fused geometry kernel. Build explicitly; never compile in a cycle."""
import ctypes
from functools import lru_cache
import hashlib
import platform
from pathlib import Path
import weakref
import numpy as np
from cached_scan_field import ScanField

SOURCE=Path(__file__).with_name('native')/'geometry.cpp'
ABI='cxx17-O3-no-fastmath-v1'


def library_path():
    digest=hashlib.sha256(SOURCE.read_bytes()+ABI.encode()+platform.machine().encode()+platform.system().encode()).hexdigest()[:16]
    return Path(__file__).with_name('acados_build')/'native_geometry'/digest/'geometry.so'


@lru_cache(maxsize=1)
def library():
    path=library_path()
    if not path.exists():return None
    try:lib=ctypes.CDLL(str(path))
    except OSError:return None
    ptr=ctypes.POINTER(ctypes.c_double)
    lib.geometry_integrate.argtypes=[ptr,ptr,ctypes.c_int,ctypes.c_double,ctypes.c_double,ptr]
    lib.geometry_integrate.restype=None
    lib.geometry_create.argtypes=[ptr,ctypes.c_int];lib.geometry_create.restype=ctypes.c_void_p
    lib.geometry_destroy.argtypes=[ctypes.c_void_p];lib.geometry_destroy.restype=None
    lib.geometry_eval.argtypes=[ctypes.c_void_p,ptr,ptr,ctypes.c_int,ctypes.c_int,ptr,ctypes.c_double,ptr,ctypes.c_int,
                               *([ctypes.c_double]*6),ptr,ctypes.POINTER(ctypes.c_ubyte)]
    lib.geometry_eval.restype=None
    return lib


def pointer(array):return array.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


class NativeGeometry:
    def __init__(self,track):
        self.track=track;self.lib=library()
        if self.lib is None:raise RuntimeError('native geometry library not built')
        xy=np.ascontiguousarray(track.xy,dtype=np.float64)
        self.handle=self.lib.geometry_create(pointer(xy),len(xy))
        if not self.handle:raise RuntimeError('native geometry allocation failed')
        weakref.finalize(self,self.lib.geometry_destroy,self.handle)

    def integrate(self,starts,steering,lf,lr):
        starts=np.ascontiguousarray(starts,dtype=float);steering=np.ascontiguousarray(steering,dtype=float)
        out=np.empty((len(starts),5,9))
        self.lib.geometry_integrate(pointer(starts),pointer(steering),len(starts),lf,lr,pointer(out))
        return out

    def supports(self,field):
        return (type(field) is ScanField and field.distance.shape==(len(field.axis),len(field.axis))
                and np.isfinite([*field.origin,field.yaw,field.resolution]).all() and field.resolution>0)

    def evaluate(self,points,progress,radius,field,project):
        shape=points.shape[:-2];discs=points.shape[-2]
        points=np.ascontiguousarray(points,dtype=float).reshape(-1,discs,2)
        progress=np.ascontiguousarray(np.broadcast_to(progress,shape),dtype=float).reshape(-1)
        result=np.empty((len(points),2));fallback=np.empty(len(points),dtype=np.uint8)
        grid=np.ascontiguousarray(field.distance,dtype=float);samples=np.ascontiguousarray(self.track.samples)
        self.lib.geometry_eval(self.handle,pointer(points),pointer(progress),len(points),discs,pointer(samples),
            self.track.length,pointer(grid),len(field.axis),field.origin[0],field.origin[1],field.yaw,
            field.axis[0],field.resolution,radius,pointer(result),fallback.ctypes.data_as(ctypes.POINTER(ctypes.c_ubyte)))
        bad=fallback.astype(bool)
        if bad.any():
            p=points[bad];ss=project(p,np.broadcast_to(progress[bad,None],p.shape[:-1]))
            result[bad,0]=np.min(field.clearance(p),axis=-1)-radius
            result[bad,1]=np.max(np.linalg.norm(p-self.track.point(ss),axis=-1),axis=-1)+radius
        return result[:,0].reshape(shape),result[:,1].reshape(shape)
