"""Maximum primal violations grouped by meaning; units are not combined."""
import numpy as np

STATE_NAMES=('x','y','yaw','vx','vy','yaw_rate','steering','acceleration','progress')
STAGE_NAMES=('corridor_lower','corridor_upper','progress_cap','lateral_acceleration','lag')

def summarize(ctl,w,p):
    w=np.asarray(w).ravel();g=np.asarray(ctl.constraint(w,p)).ravel()
    if not np.isfinite(w).all() or not np.isfinite(g).all():return {'nonfinite':True}
    gv=np.maximum(0,np.maximum(ctl.lbg-g,g-ctl.ubg))
    bv=np.maximum(0,np.maximum(ctl.lbx-w,w-ctl.ubx))
    n=ctl.cfg.steps
    result={'initial_state':float(np.max(gv[:9]))}
    for j,name in enumerate(STAGE_NAMES):
        values=gv[9+j:9+14*n+5:14]
        k=int(np.argmax(values));result[name]={'maximum':float(values[k]),'stage':k}
    for j,name in enumerate(STATE_NAMES):
        result['dynamics_'+name]=float(np.max(gv[14+j:14*n+9:14]))
        values=bv[j:9*(n+1):9];k=int(np.argmax(values))
        result['bound_'+name]={'maximum':float(values[k]),'stage':k,'value':float(w[9*k+j])}
    result['terminal_stop']=float(np.max(gv[-4:]))
    result['input_bounds']=float(np.max(bv[9*(n+1):]))
    return result
