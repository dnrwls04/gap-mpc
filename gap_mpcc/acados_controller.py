"""Compiled acados/HPIPM backend for the SAME Gap MPCC optimal-control problem.

SQP is the supported mode; a zero status is never treated as proof of
nonlinear feasibility: the shared full residual and rollout checks still apply.
"""
from dataclasses import asdict
import hashlib
import fcntl
import json
import os
from pathlib import Path
import casadi as ca
import numpy as np
from mpcc_controller import Config, MPCC, integrate


class AcadosMPCC(MPCC):
    def __init__(self,track,cfg=Config(),mode='SQP',build_root=None,globalization='MERIT_BACKTRACKING',hessian_terms='cost',iteration_limit=None,condensing_blocks=None,backtracking_factor=None):
        if mode != 'SQP':raise ValueError('unsupported mode')
        if globalization != 'MERIT_BACKTRACKING':raise ValueError('unsupported globalization')
        if hessian_terms != 'cost':raise ValueError('unsupported Hessian terms')
        if iteration_limit is not None and (type(iteration_limit) is not int or not 1<=iteration_limit<=50):
            raise ValueError('iteration limit must be an integer in [1,50]')
        if condensing_blocks is not None and (type(condensing_blocks) is not int or not 1<=condensing_blocks<=cfg.steps):
            raise ValueError('condensing blocks must be an integer in [1,steps]')
        if backtracking_factor is not None and not 0<backtracking_factor<1:
            raise ValueError('backtracking factor must be in (0,1)')
        self.hessian_terms=hessian_terms
        self.globalization=globalization
        self.mode=mode
        self.build_root=Path(build_root or Path(__file__).parent/'acados_build').resolve()
        super().__init__(track,cfg)
        if condensing_blocks is not None:self.solver.engine.update_qp_solver_cond_N(condensing_blocks)
        if iteration_limit is not None:self.solver.engine.options_set('max_iter',iteration_limit)
        if backtracking_factor is not None:self.solver.engine.options_set('globalization_alpha_reduction',backtracking_factor)
        self.solver_settings=dict(hessian_terms=hessian_terms,iteration_limit=iteration_limit or 50,
                                  condensing_blocks=condensing_blocks or min(5,cfg.steps),
                                  backtracking_factor=.7 if backtracking_factor is None else backtracking_factor)

    def create_solver(self,nlp,opts):
        return AcadosAdapter(self)


class AcadosAdapter:
    """NLP-call adapter retains all shared acceptance, warmstart and backup logic."""
    def __init__(self,controller):
        from acados_template import AcadosOcp, AcadosModel, AcadosOcpSolver
        import acados_template
        self.c=controller.cfg;c=self.c;n=c.steps
        source=Path(os.environ.get('ACADOS_SOURCE_DIR',Path(acados_template.__file__).resolve().parents[3]))
        if not (source/'lib'/'libacados.so').exists():
            raise RuntimeError('Set ACADOS_SOURCE_DIR to the compiled acados checkout')
        self.acados_commit=(source/'lib'/'git_commit_hash').read_text().strip()
        signature=json.dumps(asdict(c),sort_keys=True).encode()+controller.track.s.tobytes()+controller.track.spline.c.tobytes()+controller.mode.encode()+controller.globalization.encode()
        signature+=controller.hessian_terms.encode()
        signature+=Path(__file__).read_bytes()+Path(__file__).with_name('mpcc_controller.py').read_bytes()
        signature+=Path(__file__).with_name('global_reference.py').read_bytes()
        signature+=Path(__file__).with_name('footprint.py').read_bytes()
        signature+=Path(__file__).with_name('smooth_corridor.py').read_bytes()
        signature+=Path(__file__).with_name('local_reference.py').read_bytes()
        signature+=self.acados_commit.encode()+ca.__version__.encode()+str(source.resolve()).encode()
        key=hashlib.sha256(signature).hexdigest()[:16]
        root=controller.build_root/key;root.mkdir(parents=True,exist_ok=True)
        model=AcadosModel();model.name='gap_mpcc_'+key
        x=ca.MX.sym('x',9);u=ca.MX.sym('u',3);p=ca.MX.sym('p',11+(4 if c.local_reference else 2)*c.corridor_nodes)
        model.x=x;model.u=u;model.p=p
        model.disc_dyn_expr=integrate(x,u,c.dt,c)
        self.transition=ca.Function('transition',[x,u],[model.disc_dyn_expr])
        stage,h=controller.stage_expressions(x,p,u)
        terminal,_=controller.stage_expressions(x,p)
        self.stage_cost=ca.Function('stage_cost',[x,u,p],[stage])
        self.terminal_cost=ca.Function('terminal_cost',[x,p],[terminal])
        model.cost_expr_ext_cost=stage;model.cost_expr_ext_cost_e=terminal
        model.con_h_expr=h;model.con_h_expr_0=h
        model.con_h_expr_e=ca.vertcat(h,x[3],x[4],x[5],x[7])
        ocp=AcadosOcp();ocp.model=model
        ocp.code_gen_opts.acados_lib_path=str(source/'lib')
        ocp.code_gen_opts.acados_include_path=str(source/'include')
        ocp.code_gen_opts.code_export_directory=str(root/'c_generated_code')
        ocp.parameter_values=np.zeros(p.numel())
        ocp.cost.cost_type='EXTERNAL';ocp.cost.cost_type_e='EXTERNAL'
        idx=np.arange(3,9)
        lower=np.array([0,-2,-5,-c.steer_max,-c.brake,-controller.track.length])
        upper=np.array([c.speed_max,2,5,c.steer_max,c.accel_max,3*controller.track.length])
        ocp.constraints.idxbx=idx;ocp.constraints.lbx=lower;ocp.constraints.ubx=upper
        ocp.constraints.idxbx_e=idx;ocp.constraints.lbx_e=lower;ocp.constraints.ubx_e=upper
        ocp.constraints.x0=np.zeros(9)
        ocp.constraints.idxbu=np.arange(3)
        ocp.constraints.lbu=np.array([-c.jerk_max,-c.steer_rate,0])
        ocp.constraints.ubu=np.array([c.jerk_max,c.steer_rate,c.speed_max+1])
        lo=np.array([0,0,-1e9,-c.lateral_max,-.04]);hi=np.array([1e9,1e9,0,c.lateral_max,.04])
        ocp.constraints.lh=lo;ocp.constraints.uh=hi
        ocp.constraints.lh_0=lo;ocp.constraints.uh_0=hi
        ocp.constraints.lh_e=np.r_[lo,0,-.05,-.1,-c.brake]
        ocp.constraints.uh_e=np.r_[hi,.03,.05,.1,0]
        opt=ocp.solver_options
        opt.N_horizon=n;opt.tf=n*c.dt;opt.integrator_type='DISCRETE'
        opt.cost_scaling=np.full(n+1,c.dt) # Includes terminal cost, exactly as IPOPT.
        opt.qp_solver='PARTIAL_CONDENSING_HPIPM';opt.qp_solver_cond_N=min(5,n)
        opt.qp_solver_iter_max=100
        opt.nlp_solver_type=controller.mode;opt.nlp_solver_max_iter=50
        opt.hessian_approx='EXACT'
        opt.exact_hess_dyn=0
        opt.exact_hess_constr=0
        opt.regularize_method='PROJECT';opt.levenberg_marquardt=.01
        opt.nlp_solver_tol_stat=1e-3;opt.nlp_solver_tol_eq=1e-4
        opt.nlp_solver_tol_ineq=1e-4;opt.nlp_solver_tol_comp=1e-3
        opt.globalization=controller.globalization;opt.timeout_max_time=c.max_cpu_time
        opt.print_level=0
        json_file=root/'ocp.json'
        library=root/'c_generated_code'/f'libacados_ocp_solver_{model.name}.so'
        ocp.code_gen_opts.json_file=str(json_file)
        # A library may exist while the linker is still writing it. Serialize
        # generation/loading and mark ready only after successful initialization.
        with (root/'.build.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            ready=library.exists() and json_file.exists() and (root/'ready').exists()
            if ready:
                # Our content fingerprint is stricter than an object-identity
                # hash. Load that exact compiled artifact without regeneration.
                self.engine=AcadosOcpSolver(None,json_file=str(json_file),generate=False,build=False,verbose=False)
            else:
                self.engine=AcadosOcpSolver(ocp,verbose=False)
            (root/'ready').touch()

        self.build_directory=root
        self._stats=dict(success=False,return_status='not_run',backend='acados')

    def __call__(self,*,x0,p,**unused):
        c=self.c;n=c.steps;e=self.engine
        xx=np.asarray(x0[:9*(n+1)]).reshape(n+1,9)
        uu=np.asarray(x0[9*(n+1):]).reshape(n,3)
        # Reset QP/dual memory, then explicitly supply the shared shifted primal seed.
        e.reset()
        for k in range(n+1):
            e.set(k,'p',p);e.set(k,'x',xx[k])
            if k<n:e.set(k,'u',uu[k])
        e.constraints_set(0,'lbx',p[:9]);e.constraints_set(0,'ubx',p[:9])
        status=e.solve()
        xx=np.asarray([e.get(k,'x') for k in range(n+1)])
        uu=np.asarray([e.get(k,'u') for k in range(n)])
        self._stats=dict(success=status==0,return_status=f'ACADOS_{status}',backend='acados',
                         solve_ms=1000*float(e.get_stats('time_tot')),iterations=int(e.get_stats('sqp_iter')))
        return {'x':np.r_[xx.ravel(),uu.ravel()]}

    def stats(self):return self._stats
