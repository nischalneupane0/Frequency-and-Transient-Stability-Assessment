classdef GFM
% Grid-forming VSM, Q-V droop, adaptive damping, VI/CSA and coupled network limiter.
% Static methods; physical parameters use device pu unless noted.
methods (Static)

function p=gfm_base_parameters(p)
% Shared GFM droop and coupling settings (device pu).
% --- GFM data shared with the rest of the code ------------------------------
p.Rgfm  = .05;             % GFM frequency droop (5 %)  -> D = 1/Rgfm = 20
p.gfmXc = .15;             % GFM coupling reactance (device pu)

end

function rg = gfm_parameters(p)
% All values are in device per-unit unless stated otherwise.
rg.H  = 0.25;             % virtual inertia (s), original engineering choice
                          % guided by the isolated GFM benchmark; not calibrated.
rg.D  = 1/p.Rgfm;         % damping = 1/R_droop  (5 % droop -> 20)
rg.wp = 2*pi*50;          % P measurement filter (rad/s)
rg.nq = .05;              % Q-V droop gain (pu/pu)
rg.wq = 2*pi*5;           % Q measurement filter (rad/s)
rg.Emin = .85;            % internal-voltage lower limit (pu)
rg.Emax = 1.25;           % internal-voltage upper limit (pu)
rg.Rc = .01;              % coupling resistance (device pu)
rg.Xc = p.gfmXc;          % coupling reactance  (device pu)
rg.Ith = 1.00;            % current above which the virtual impedance acts (pu)
rg.Imax = 1.25;           % current saturation (CSA) limit (pu)
rg.kpRvi = .65;           % virtual-impedance gain
rg.sigma = 3.0;           % virtual-impedance X/R ratio
rg.adaptDamp = true;      % enable adaptive damping
rg.Dg = 40;               % adaptive-damping gain
% Numerical settings only (do not alter the physical control law).
rg.solveTol = 1e-10;      % maximum |m - |I|/ratio| in device pu
rg.solveMaxIter = 60;     % per starting point
rg.solveWarmIter = 5;     % inexpensive damped fixed-point warm-up
rg.solveMode = 'safeguarded'; % or legacy for controlled comparison
end

function x=gfm_initial_state(n,p,i)
% Start VSM at nominal frequency, with P and Q filters at equilibrium.
ratio=p.rating(i)/p.Sbase;
x=[n.delta0(i);0;n.P0(i)/ratio;n.Q0(i)/ratio];
end

function dx=gfm_network_rhs(x,p,i,P0,Pe,Qe,Im)
% Four VSM states: [delta; frequency deviation pu; Pf; Qf].
% P0, Pe, Qe are system pu; current Im and filters are device pu.
ratio=p.rating(i)/p.Sbase; rg=p.rg;
Deff=GFM.rgfm_damp(Im,rg);
dx=[p.ws*x(2); ...
    (P0/ratio-x(3)-Deff*x(2))/(2*rg.H); ...
    rg.wp*(Pe/ratio-x(3)); ...
    rg.wq*(Qe/ratio-x(4))];
end

function dz = gfm_isolated_rhs(z, post, step, pref, p)
% Isolated GFM on an ideal bus (V = 1, so |I| = Pe). State z = [dw; Pf].
rg = p.rg;
Pe = pref + double(post)*step;                  % load seen by the GFM
Deff = GFM.rgfm_damp(abs(Pe), rg);                  % adaptive damping
dz = [(pref - z(2) - Deff*z(1))/(2*rg.H);       % swing equation
      rg.wp*(Pe - z(2))];                       % P filter
end

function Em = rgfm_em(Qf, Em0, Q0dev, rg)
% Q-V droop with limits: Em = Em0 - nq*(Qf - Q0), clipped to [Emin, Emax].
Em = min(rg.Emax, max(rg.Emin, Em0 - rg.nq*(Qf - Q0dev)));
end

function D = rgfm_damp(Im, rg)
% Adaptive damping: grows linearly with the current above the threshold.
D = rg.D;
if rg.adaptDamp && Im > rg.Ith
    D = rg.D + rg.Dg*(Im - rg.Ith);
end
end

function Z = rgfm_vi(m, rg)
% Linear virtual impedance (device pu) for current magnitude m:
%   Zvi = kpRvi*(1 + j*sigma)*max(0, m - Ith)
Z = rg.kpRvi*(1 + 1i*rg.sigma)*max(0, m - rg.Ith);
end

function [V, I, Mdev, ok, res, limDiag] = gfm_limited_solve(net, E, B0, S, M0, Vseed, p)
% Solve the SAME two-stage VI/CSA algebraic model as the legacy version.
% Residual: F_i(m) = |I_i(Zvi(m))|/ratio_i - m_i. No change to VI gain,
% current threshold, physical impedance, damping, saturation phase or Imax.
rg=p.rg; ng=p.ng; ratio=p.rating(:)/p.Sbase;
limDiag=[];
if strcmpi(rg.solveMode,'legacy')
    assert(nargout<6,'Limiter trajectory diagnostics require safeguarded mode.');
    [V,I,Mdev,ok,res]=GFM.gfm_limited_solve_legacy(net,E,B0,S,M0,Vseed,p); return
end
assert(strcmpi(rg.solveMode,'safeguarded'),'Unknown GFM solve mode.');
isG=(net.types(:)==3); m=max(0,M0(:)); m(~isG)=0;
Zvi=zeros(ng,1); clamped=false(ng,1); Iclamp=zeros(ng,1);
V=Vseed; I=zeros(ng,1); Mdev=NaN(ng,1); ok=false; res=Inf;
% At least one new clamp is installed on each nonterminal pass. The bound
% below is sufficient even if additional converters saturate sequentially.
for pass=1:nnz(isG)+1
    ix=find(isG & ~clamped);
    [m,V,I,Zvi,conv,res,err]=GFM.gfm_vi_root(net,E,B0,S,m,Zvi,clamped,Iclamp,ix,ratio,p,V);
    if ~conv
        GFM.limiter_stats('nonconv');
        error('GFM_LIMITER_NONCONVERGENCE: residual %.6g device pu; %d active GFM(s), CSA pass %d.',err,numel(ix),pass);
    end
    Mdev=abs(I)./ratio;
    newc=(isG & ~clamped & Mdev>rg.Imax*(1+1e-9));
    if ~any(newc)
        % Validate final network and VI equation on the remaining Thevenin GFMs.
        assert(all(isfinite(V)) && all(isfinite(I)) && all(isfinite(Mdev)), ...
            'GFM_LIMITER_INVALID: nonfinite network solution.');
        assert(all(Mdev(isG)<=rg.Imax+1e-7),'GFM_LIMITER_INVALID: final current exceeds Imax.');
        assert(err<=rg.solveTol,'GFM_LIMITER_INVALID: VI residual exceeds tolerance.');
        Ybase=net.Ynn; inj=B0;
        for j=1:ng
            if net.types(j)==4, continue; end
            bus=p.genbus(j); Ybase(bus,bus)=Ybase(bus,bus)-net.Yg(j);
            inj(bus)=inj(bus)+I(j);
        end
        if ~(isfield(net,'linear') && net.linear)
            li=net.loadIdx; inj(li)=inj(li)-conj(S(li)./V(li));
        end
        kres=norm(Ybase*V-inj,inf)/max(1,norm(inj,inf));
        assert(isfinite(kres) && kres<=1e-8,'GFM_LIMITER_INVALID: nodal current balance residual exceeds tolerance.');
        if any(clamped)
            assert(max(abs(Mdev(clamped)-rg.Imax))<=1e-7,'GFM_LIMITER_INVALID: CSA mismatch.');
        end
        if nargout>=6
            % Zvi is on system base. Clamped sources are Norton injections,
            % so their series VI is no longer applied to the final network.
            applied=Zvi.*ratio; applied(clamped)=0;
            limDiag=struct('ZviDevice',applied,'CSA',clamped);
        end
        ok=true; return
    end
    clamped(newc)=true;
    Iclamp(newc)=I(newc).*(rg.Imax*ratio(newc)./abs(I(newc)));
end
error('GFM_LIMITER_NONCONVERGENCE: CSA active-set pass limit.');
end

function [m,V,I,Zvi,conv,res,err] = gfm_vi_root(net,E,B0,S,m,Zvi,clamped,Iclamp,ix,ratio,p,Vseed)
% Gfm vi root.
rg=p.rg; conv=false; err=Inf; V=Vseed; I=zeros(p.ng,1); res=Inf;
if isempty(ix)
    [V,I,ok,res]=GFM.lim_state(net,E,B0,S,Zvi,clamped,Iclamp,p,Vseed);
    conv=ok && all(isfinite(V)) && all(isfinite(I));
    if conv, err=0; end
    return
end
% Deterministic starts. First follow the original no-limiter-current seed;
% fallback starts are numerical alternatives, not different controllers.
starts=[m(ix), min(m(ix),rg.Imax), rg.Ith*ones(numel(ix),1), zeros(numel(ix),1)];
best=Inf;
for k=1:size(starts,2)
    u=starts(:,k); seed=Vseed;
    [f,v,i,z,valid,r]=GFM.gfm_vi_residual(u,net,E,B0,S,Zvi,clamped,Iclamp,ix,ratio,p,seed);
    if ~valid, continue; end
    % Cheap fixed-point warm-up. Accept only residual-reducing steps.
    for it=1:rg.solveMaxIter
        en=norm(f,inf); best=min(best,en);
        if en<=rg.solveTol
            m(ix)=u; V=v; I=i; Zvi=z; res=r; err=en; conv=true; return
        end
        accepted=false;
        if it<=rg.solveWarmIter
            [accepted,un,fn,vn,in,zn,rn]=GFM.gfm_vi_line(u,f,.25*f,net,E,B0,S,Zvi,clamped,Iclamp,ix,ratio,p,v);
        end
        if ~accepted
            % Forward (backward fallback) differences on the SAME residual. A
            % failed perturbed PQ root is not a physical instability verdict.
            J=zeros(numel(ix)); goodJ=true;
            for j=1:numel(ix)
                h=1e-6*max(1,abs(u(j))); up=u; up(j)=up(j)+h;
                [fp,~,~,~,vp]=GFM.gfm_vi_residual(up,net,E,B0,S,Zvi,clamped,Iclamp,ix,ratio,p,v);
                if vp, J(:,j)=(fp-f)/h;
                elseif u(j)>=h
                    um=u; um(j)=um(j)-h;
                    [fm,~,~,~,vm]=GFM.gfm_vi_residual(um,net,E,B0,S,Zvi,clamped,Iclamp,ix,ratio,p,v);
                    if vm, J(:,j)=(f-fm)/h; else, goodJ=false; break; end
                else, goodJ=false; break; end
            end
            if goodJ && all(isfinite(J(:)))
                % Newton first; damped least squares for a poorly conditioned
                % Jacobian or a rejected Newton step. No toolbox dependency.
                if rcond(J)>1e-12
                    d=-J\f;
                    [accepted,un,fn,vn,in,zn,rn]=GFM.gfm_vi_line(u,f,d,net,E,B0,S,Zvi,clamped,Iclamp,ix,ratio,p,v);
                end
                if ~accepted
                    scale=max(1,norm(J,'fro')^2);
                    for lam=[1e-8 1e-5 1e-2 1 100]*scale
                        d=-(J'*J+lam*eye(numel(ix)))\(J'*f);
                        [accepted,un,fn,vn,in,zn,rn]=GFM.gfm_vi_line(u,f,d,net,E,B0,S,Zvi,clamped,Iclamp,ix,ratio,p,v);
                        if accepted, break; end
                    end
                end
            end
        end
        if ~accepted
            [accepted,un,fn,vn,in,zn,rn]=GFM.gfm_vi_line(u,f,.25*f,net,E,B0,S,Zvi,clamped,Iclamp,ix,ratio,p,v);
        end
        if ~accepted, break; end
        u=un; f=fn; v=vn; i=in; z=zn; r=rn;
        % Include the final accepted iterate in the convergence test.
        if norm(f,inf)<=rg.solveTol
            m(ix)=u; V=v; I=i; Zvi=z; res=r; err=norm(f,inf); conv=true; return
        end
        best=min(best,norm(f,inf));
    end
end
err=best;
end

function [f,V,I,Z,ok,res] = gfm_vi_residual(u,net,E,B0,S,Z,clamped,Iclamp,ix,ratio,p,Vseed)
% Gfm vi residual.
for j=1:numel(ix)
    q=ix(j); Z(q)=GFM.rgfm_vi(u(j),p.rg)/ratio(q);
end
[V,I,ok,res]=GFM.lim_state(net,E,B0,S,Z,clamped,Iclamp,p,Vseed);
ok=ok && all(isfinite(V)) && all(isfinite(I));
f=NaN(size(u));
if ok, f=abs(I(ix))./ratio(ix)-u; ok=all(isfinite(f)); end
end

function [accepted,u1,f1,V1,I1,Z1,r1] = gfm_vi_line(u,f,d,net,E,B0,S,Z,clamped,Iclamp,ix,ratio,p,Vseed)
% Gfm vi line.
accepted=false; u1=u; f1=f; V1=Vseed; I1=zeros(p.ng,1); Z1=Z; r1=Inf;
if any(~isfinite(d)), return; end
% Limit very large search steps; line search remains within m >= 0.
cap=max(1,norm(u,inf)); d=d*min(1,cap/max(norm(d,inf),eps));
merit=norm(f,2);
for a=2.^(-(0:16))
    trial=max(0,u+a*d);
    if all(trial==u), continue; end
    [ft,vt,it,zt,ok,rt]=GFM.gfm_vi_residual(trial,net,E,B0,S,Z,clamped,Iclamp,ix,ratio,p,Vseed);
    if ok && (norm(ft,inf)<=p.rg.solveTol || norm(ft,2)<merit*(1-1e-4*a))
        accepted=true; u1=trial; f1=ft; V1=vt; I1=it; Z1=zt; r1=rt; return
    end
end
end

function [V, I, Mdev, ok, res] = gfm_limited_solve_legacy(net, E, B0, S, M0, Vseed, p)
% Current limiter of the GFMs for the whole network. It is only called when
% a GFM current exceeds Ith, and works in two stages:
%   1) Virtual impedance: Zvi_i = Zvi(m_i)/ratio_i is placed in series with
%      the coupling impedance of GFM i, where m_i = |I_i|/ratio_i is its
%      current in device pu. Since m_i depends on Zvi_i, it is found by a
%      damped fixed-point iteration.
%   2) Current saturation (CSA): if m_i still exceeds Imax, the current is
%      clamped to Imax with the phase it had after stage 1. The GFM is then
%      treated as a constant-current source.
% Inputs : net    network data          E     internal EMFs
%          B0     fixed current injections (the GFL)
%          S      bus loads             M0    initial current magnitudes
%          Vseed  starting bus voltages
% Outputs: V (bus voltages), I (source currents), Mdev (currents, device pu)
ng = p.ng;
rg = p.rg;
ratio = p.rating(:)/p.Sbase;
isG = (net.types(:) == 3);                      % which sources are GFMs

m = M0(:);  m(~isG) = 0;                        % current magnitudes (device pu)
Zvi = zeros(ng,1);
for i = find(isG)'
    Zvi(i) = GFM.rgfm_vi(m(i), rg)/ratio(i);        % initial virtual impedance
end

clamped = false(ng,1);                          % GFMs that are saturated (CSA)
Iclamp  = zeros(ng,1);                          % their fixed currents
V = Vseed;  I = zeros(ng,1);
alpha = .25;                                    % fixed-point relaxation

for pass = 1:3
    act = isG & ~clamped;                       % GFMs limited by virtual impedance

    conv = false;
    aIt = alpha;  errPrev = Inf;                 % adaptive relaxation (see below)
    % Fixed-point loop: update m until it agrees with Zvi(m).
    for it = 1:300
        [V, I, ok, res] = GFM.lim_state(net, E, B0, S, Zvi, clamped, Iclamp, p, V);
        if ~ok, Mdev = NaN(ng,1); return; end
        mnew = abs(I)./ratio;
        if ~any(act), conv = true; break; end
        err = max(abs(mnew(act) - m(act)));
        if err < 1e-10, conv = true; break; end
        % Step size: halve it when the error grew (the iteration is oscillating),
        % let it recover slowly otherwise.
        if err > errPrev, aIt = max(aIt/2, 0.02); else, aIt = min(aIt*1.05, 0.5); end
        errPrev = err;
        m(act) = m(act) + aIt*(mnew(act) - m(act));
        for i = find(act)'
            Zvi(i) = GFM.rgfm_vi(m(i), rg)/ratio(i);
        end
    end
    if ~conv
        GFM.limiter_stats('nonconv');
        if isfield(p,'requireLimiterConvergence') && p.requireLimiterConvergence
            error('GFM_LIMITER_NONCONVERGENCE: virtual-impedance iteration did not converge.');
        end
    end

    % A GFM that still exceeds Imax is saturated and solved again.
    newc = act & (mnew > rg.Imax*(1 + 1e-9));
    if ~any(newc), break; end
    clamped(newc) = true;
    Iclamp(newc)  = I(newc).*(rg.Imax*ratio(newc)./abs(I(newc)));
end

% Final network solution with the converged limiter state.
[V, I, ok, res] = GFM.lim_state(net, E, B0, S, Zvi, clamped, Iclamp, p, V);
Mdev = abs(I)./ratio;
if isfield(p,'requireLimiterConvergence') && p.requireLimiterConvergence
    assert(ok && all(isfinite(V)) && all(isfinite(Mdev)), 'Invalid current-limiter network solution.');
    assert(all(Mdev(isG)<=rg.Imax+1e-7),'GFM limiter final current exceeds Imax.');
end
end

function [V, I, ok, res] = lim_state(net, E, B0, S, Zvi, clamped, Iclamp, p, Vseed)
% One network solution for a given set of virtual impedances and saturated
% GFMs. The GFL injections are already contained in B0.
%   - GFM          : Thevenin source with impedance Zsrc + Zvi
%   - saturated GFM: constant-current injection Iclamp
%   - SG           : Thevenin source, unchanged
% The constant-power loads are solved with Newton iterations.
ng  = p.ng;
Ynn = net.Ynn;  B = B0;
Ygv = zeros(ng,1);  I = zeros(ng,1);

for i = 1:ng
    t = net.types(i);
    if t == 4, continue; end                    % GFL already in B0
    b = p.genbus(i);

    % Source admittance used in this solve.
    if t == 3
        if clamped(i), Ygn = 0; else, Ygn = 1/(net.Zsrc(i) + Zvi(i)); end
    else
        Ygn = net.Yg(i);
    end

    Ynn(b,b) = Ynn(b,b) + Ygn - net.Yg(i);      % swap old source admittance
    if t == 3 && clamped(i)
        B(b) = B(b) + Iclamp(i);                 % clamped: current injection
    else
        B(b) = B(b) + Ygn*E(i);                  % Norton equivalent of E
    end
    Ygv(i) = Ygn;
end

% Open-circuit bus voltages, then constant-PQ load solve.
GFM.limiter_stats('call');
li = net.loadIdx;
linearNet = isfield(net,'linear') && net.linear;
if linearNet
    Vopen = Ynn\B;                              % linear network: one solve, no inverse
else
    Z = Ynn\eye(p.nb);
    Vopen = Z*B;
end
if linearNet
    % Fault study: constant-impedance loads are inside Ynn, no Newton solve.
    ok = true;  res = 0;  V = Vopen;
else
    Sl = S(li);  Zll = Z(li,li);  vopen = Vopen(li);  vpf = Vseed(li);
    vang = exp(1i*angle(vopen));

    % Try several starting points and accept only the high-voltage solution.
    seeds = [vpf, vopen, vang, vpf + .5*(vopen - vpf), vpf + .2*(vopen - vpf)];
    ok = false;  res = Inf;  V = NaN(p.nb,1);  VL = [];
    for g = 1:size(seeds,2)
        [vt, conv, rt] = GFM.mixed_newton_full_step(seeds(:,g), vopen, Sl, Zll, ...
                                                p.loadTol, 40);
        if conv && min(abs(vt)) > p.mixedVoltageRootFloor
            VL = vt;  res = rt;  ok = true;  break
        end
    end
    if ~ok, return; end

    % All bus voltages.
    V = Vopen - Z(:,li)*conj(Sl./VL);
end

% Source currents.
for i = 1:ng
    t = net.types(i);
    if t == 4, continue; end
    if t == 3 && clamped(i)
        I(i) = Iclamp(i);
    else
        I(i) = Ygv(i)*(E(i) - V(p.genbus(i)));
    end
end
end

function [v, ok, residual] = mixed_newton_full_step(v0, vopen, S, Zll, tol, maxIter)
% Newton solution of the constant-power load equations, using the exact
% Jacobian in rectangular coordinates:
%     F(v) = v - vopen + Zll*conj(S./v) = 0
% Full Newton steps are accepted even if the mismatch does not decrease at
% every iteration. Requiring a monotonic decrease made the solver fail at
% about t = 7.7 s in an earlier version. Only steps that would bring a
% voltage close to zero are shortened.
v = v0(:);  nl = numel(v);  I = eye(nl);
ok = false;  residual = Inf;

for it = 1:maxIter
    if any(~isfinite(real(v))) || any(~isfinite(imag(v))) || min(abs(v)) < .03
        return
    end
    F = v - vopen + Zll*conj(S./v);
    residual = max(abs(F));
    if residual < tol, ok = true; return; end

    % Jacobian of F with respect to [real(v); imag(v)].
    c  = -conj(S)./(conj(v).^2);
    ZC = Zll*diag(c);
    Ja = I + ZC;
    Jb = 1i*(I - ZC);
    J  = [real(Ja), real(Jb); imag(Ja), imag(Jb)];
    if rcond(J) < 1e-13, return; end

    step = J\[real(F); imag(F)];
    dv   = complex(step(1:nl), step(nl+1:end));
    vtry = v - dv;

    % Halve the step only if it would bring a voltage close to zero.
    if min(abs(vtry)) < .03
        alpha = 1;
        for ls = 1:12
            alpha = alpha/2;
            vtry  = v - alpha*dv;
            if min(abs(vtry)) >= .03, break; end
        end
    end
    v = vtry;
end

% Final convergence check after the last iteration.
if all(isfinite(v)) && min(abs(v)) >= .03
    residual = max(abs(v - vopen + Zll*conj(S./v)));
    ok = (residual < tol);
end
end

function out = limiter_stats(cmd)
% Diagnostic counters: [limiter network solves, model evaluations,
% limiter loops that did not converge].
persistent n
if isempty(n), n = [0 0 0]; end
switch cmd
    case 'reset',   n = [0 0 0];
    case 'call',    n(1) = n(1) + 1;
    case 'rhs',     n(2) = n(2) + 1;
    case 'nonconv', n(3) = n(3) + 1;
end
out = n;
end

end % methods
end % classdef
