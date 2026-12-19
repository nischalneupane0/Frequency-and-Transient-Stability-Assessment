classdef GFL
% Grid-following PLL, P/Q controls, current injection and tracking diagnostics.
% Static methods; physical parameters use device pu unless noted.
% State vector (9 states):
%   1 PLL angle; 2 filtered phase error; 3 PLL integrator;
%   4/5 filtered P/Q; 6/7 P/Q integrators; 8 reactive-current state;
%   9 active-current state. This dq convention is inherited, not swapped.
% The PLL tracks local PCC phase; GFL frequency is not in system RoCoF.
methods (Static)

function g = gfl_parameters(p)
% Gfl parameters.
g.ratio = p.rating(1)/p.Sbase;    % device-to-system current ratio (= 2)
g.wb = p.ws;                      % base angular frequency (rad/s)
g.f0 = p.f0;                      % nominal frequency (Hz)

% PLL and power-controller gains (Kenyon 2021, Table I, before the
% conversion to the peak-dq base).
g.KpPLL = 50*sqrt(2/3);   g.KiPLL = 410*sqrt(2/3);
g.KpPQ  = 2*sqrt(3/2);    g.KiPQ  = 20*sqrt(3/2);

% Filter cut-offs and current-loop time constant.
g.aPLL     = 1.32*60;             % PLL phase-detector filter (rad/s)
g.aPower   = .132*60;             % P and Q measurement filters (rad/s)
g.Tcurrent = .005;                % converter current response (s)

% Limits.
g.Imax = 1.10;                    % current magnitude limit (pu)
g.Smax = 1.0;                     % apparent-power reference limit (pu)
g.Pmax = 1.0;  g.Qmax = 1.0;      % P and Q reference limits (pu)
g.wMin = .8*g.wb;                 % PLL frequency lower limit
g.wMax = 1.1*g.wb;                % PLL frequency upper limit

% PLL freeze at low voltage: the gate is 0 below vPLLFreezeLo and 1 above
% vPLLFreezeHi.
g.pllFreeze    = true;
g.vPLLFreezeLo = .40;
g.vPLLFreezeHi = .60;

% Voltage-dependent reactive-current support.
g.vSupportStart = .90;            % support starts below this voltage (pu)
g.Kqv = 2.0;                      % support gain (pu current per pu voltage)

% Reactive priority in the current limiter below this voltage.
g.vReactivePriority = .90;
g.vReactiveBand     = .05;        % blend width above it (pu); circular limit from 0.95 pu

% Q-loop hold: the gate on the Q error goes from 0 at vQHoldLo to 1 at
% vQHoldHi, so the Q loop does not work against the support current.
g.qHoldDuringSupport = true;
g.vQHoldLo = .80;
g.vQHoldHi = .90;
% Active controller: original back-calculation tuning, not plant calibrated.
g.antiWindupMode='backcalc';
g.TawPQ=.05;                 % P/Q back-calculation tracking time (s)
g.TawPLL=.10;                % PLL back-calculation tracking time (s)
g.activeCapSmooth=.02;       % near-zero active-current headroom smoothing (pu)

end

function x = gfl_initialize(V, Iinj_sys, g)
% Steady-state initial condition for the PCC voltage V and the injected
% current Iinj_sys (system pu). The PI integrators are set so that their
% output equals the present current, which gives zero derivatives at t = 0.
assert(isfinite(abs(V)) && abs(V) > 0, 'GFL initialization at invalid PCC voltage.');
theta = angle(V);
Idev  = 1i*(Iinj_sys/g.ratio)*exp(-1i*theta);   % current in the PLL dq frame
Sdev  = V*conj(Iinj_sys)/g.ratio;                % power on the device base
P = real(Sdev);  Q = imag(Sdev);
assert(abs(Idev) <= g.Imax + 1e-9, 'GFL initial current > Imax.');
assert(P^2 + Q^2 <= g.Smax^2 + 1e-9, 'GFL initial apparent power > Smax.');
x = [theta; 0; 0; P; Q; ...
     imag(Idev)/g.KiPQ; real(Idev)/g.KiPQ; ...
     real(Idev); imag(Idev)];
end

function Iinj_sys = gfl_current_injection(x, g)
% Current injected into the network (system pu): device dq-frame current
% rotated by the PLL angle and scaled by the device ratio.
Idev = x(8) + 1i*x(9);
Iinj_sys = g.ratio*(-1i*Idev)*exp(1i*x(1));
end

function [IrefLimited, IrefRaw, limited, eP, eQ, qGate] = ...
        gfl_current_reference(x, Vmag, Pref, Qref, g)
% Outer P-Q PI loop, voltage support and current limiter.
% The real part of Iref controls the reactive power and the imaginary part
% controls the active power.
[Pref, Qref] = GFL.gfl_power_limits(Pref, Qref, g);
eP = Pref - x(4);                               % active-power error
eQ = Qref - x(5);                               % reactive-power error
qGate = GFL.gfl_q_gate(Vmag, g);                    % Q-loop hold gate

IrefPI = g.KpPQ*(qGate*eQ + 1i*eP) + g.KiPQ*(x(7) + 1i*x(6));

% Reactive-current support at low voltage.
IqSupport = g.Kqv*max(0, g.vSupportStart - Vmag);
IrefRaw = IrefPI + IqSupport;

% Current limiter: reactive priority at low voltage, circular limit at normal
% voltage. The two are blended over g.vReactiveBand above g.vReactivePriority
% (priority below 0.90 pu, circular from 0.95 pu). A hard switch at 0.90 pu
% stalled the ODE solver right after a fault was cleared, when the voltage
% recovers through the threshold. The load-step cases stay above 0.95 pu, so
% their results do not change.
IreactiveLimited = min(max(real(IrefRaw), -g.Imax), g.Imax);
headroomSq = max(0, g.Imax^2 - IreactiveLimited^2);
IactiveAvailable = sqrt(headroomSq);
if strcmpi(g.antiWindupMode,'backcalc') && g.activeCapSmooth > 0
    % sqrt(s) has an unbounded slope at s=0. Match its value AND slope at
    % s=epsI^2 with a conservative C1 polynomial inside the tiny interval.
    % This never increases the active-current capacity or violates Imax.
    epsI = g.activeCapSmooth;
    if headroomSq < epsI^2
        u = headroomSq/epsI^2;
        IactiveAvailable = epsI*(1.5*u - 0.5*u^2);
    end
end
IactiveLimited   = min(max(imag(IrefRaw), -IactiveAvailable), IactiveAvailable);
IrefPriority = IreactiveLimited + 1i*IactiveLimited;
IrefCircular = IrefRaw;
if abs(IrefRaw) > g.Imax
    IrefCircular = IrefRaw*(g.Imax/abs(IrefRaw));
end
wCircular = GFL.gfl_smooth_step((Vmag - g.vReactivePriority)/g.vReactiveBand);
IrefLimited = wCircular*IrefCircular + (1 - wCircular)*IrefPriority;
limited = abs(IrefLimited - IrefRaw) > 1e-10;   % true while the limiter is active
end

function dx = gfl_dynamic_rhs(~, x, Vbus, Pref, Qref, g)
% State derivatives of one GFL (states are listed at the top of Section 4).
%   Vbus = PCC voltage phasor, Pref and Qref = power references (device pu).
assert(isfinite(abs(Vbus)), 'GFL PCC voltage is not finite.');
Iinj = GFL.gfl_current_injection(x, g);
Sdev = Vbus*conj(Iinj)/g.ratio;                 % measured power (device pu)
Vmag = abs(Vbus);

% --- PLL: phase detector, PI controller, frequency limits ---------------
Vdq  = 1i*Vbus*exp(-1i*x(1));
ePLL = -real(Vdq);                              % positive for a lagging PLL
wRaw = g.wb + g.KpPLL*x(2) + g.KiPLL*x(3);
wPLL = min(max(wRaw, g.wMin), g.wMax);

% PLL anti-windup: track the saturated PI output continuously. The
% correction is exactly zero when the PLL frequency is not saturated.
if strcmpi(g.antiWindupMode,'backcalc')
    dxiPLL = x(2) + (wPLL-wRaw)/(g.KiPLL*g.TawPLL);
else
    dxiPLL = x(2);
    if (wRaw >= g.wMax && x(2) > 0) || (wRaw <= g.wMin && x(2) < 0)
        dxiPLL = 0;
    end
end

% --- Current reference and first-order current response -----------------
[IrefLimited, IrefRaw, limited, eP, eQ, qGate] = ...
    GFL.gfl_current_reference(x, Vmag, Pref, Qref, g);
eQeff = qGate*eQ;                               % Q error after the hold gate
Idev = x(8) + 1i*x(9);
dI = (IrefLimited - Idev)/g.Tcurrent;

dx = [wPLL - g.wb;                              % 1: PLL angle
      g.aPLL*(ePLL - x(2));                     % 2: phase-detector filter
      dxiPLL;                                   % 3: PLL integrator
      g.aPower*(real(Sdev) - x(4));             % 4: P filter
      g.aPower*(imag(Sdev) - x(5));             % 5: Q filter
      eP;                                       % 6: P PI integrator
      eQeff;                                    % 7: Q PI integrator
      real(dI);                                 % 8: reactive current
      imag(dI)];                                % 9: active current

% Continuous back-calculation: the integrators track the actual limited
% reference. Divide by Ki because the states store integrated error, not
% the PI output itself. No discontinuous Boolean freezing at the limit.
% Apply qGate to the entire Q derivative so LVRT Q-loop hold is retained.
if strcmpi(g.antiWindupMode,'backcalc')
    deltaI = IrefLimited-IrefRaw;
    dx(6) = eP + imag(deltaI)/(g.KiPQ*g.TawPQ);
    dx(7) = qGate*(eQ + real(deltaI)/(g.KiPQ*g.TawPQ));
elseif limited
    % Original controller, available for reproducibility / A-B comparison.
    excessReactive = real(IrefRaw - IrefLimited);
    excessActive   = imag(IrefRaw - IrefLimited);
    if eQeff*excessReactive > 0, dx(7) = 0; end
    if eP*excessActive > 0,      dx(6) = 0; end
end

% Freeze the PLL at low voltage (states 1 to 3 only).
dx(1:3) = GFL.gfl_pll_gate(Vmag, g)*dx(1:3);
end

function [P, Q] = gfl_power_limits(P, Q, g)
% Limit the P and Q references; Q is also limited by the apparent power.
P = max(-g.Pmax, min(g.Pmax, P));
Q = max(-g.Qmax, min(g.Qmax, Q));
Qavailable = sqrt(max(0, g.Smax^2 - P^2));
Q = max(-Qavailable, min(Qavailable, Q));
end

function gate = gfl_pll_gate(Vmag, g)
% Smooth gate from 0 to 1 that freezes the PLL at very low voltage.
if ~g.pllFreeze
    gate = ones(size(Vmag));
    return;
end
gate = GFL.gfl_smooth_step((Vmag - g.vPLLFreezeLo)/(g.vPLLFreezeHi - g.vPLLFreezeLo));
end

function gate = gfl_q_gate(Vmag, g)
% Smooth gate from 0 to 1 that holds the Q loop during voltage support.
if ~g.qHoldDuringSupport
    gate = ones(size(Vmag));
    return;
end
gate = GFL.gfl_smooth_step((Vmag - g.vQHoldLo)/(g.vQHoldHi - g.vQHoldLo));
end

function s = gfl_smooth_step(u)
% Smoothstep 3u^2 - 2u^3, with u limited to the range [0, 1].
u = min(max(u, 0), 1);
s = u.^2.*(3 - 2*u);
end

function g = gfl_unit(p, i)
% GFL parameters of unit i. The device-to-system ratio follows the unit's own
% rating, so a GFL that is a share of a 200 MVA bus device is on the right base.
g = p.gfl;
g.ratio = p.rating(i)/p.Sbase;
end

function v=mech_max(x)
% Mech max.
x=x(isfinite(x)); if isempty(x), v=NaN; else, v=max(x); end
end

function v=mech_min(x)
% Mech min.
x=x(isfinite(x)); if isempty(x), v=NaN; else, v=min(x); end
end

function [a,tr]=revision_pll_one(t,stage,v,pl,p,ta)
% Measure one GFL tracking quality without differentiating across switching.
r=p.rev; t=t(:); stage=stage(:); v=v(:); pl=pl(:); n=numel(t);
valid=isfinite(v)&isfinite(pl)&abs(v)>=r.voltageMin;
e=angle(exp(1i*pl).*conj(v)); e(~isfinite(v)|abs(v)<p.sweep.pllVoltageFloor)=NaN;
% Separate phase observability for phase-history vs active-lock eligibility.
% .60 pu is required for lock; .20 pu for provisional phase-history
% diagnostics. Never bridge low voltage or network switching.
legacyObs=isfinite(e)&abs(v)>=p.sweep.pllVoltageFloor;
obs=isfinite(e)&abs(v)>=r.historyVoltageMin;
[~,branch,historySeg,amb]=GFL.revision_segments(t,e,obs,stage,r,p.dt);
[u,~,seg,~]=GFL.revision_segments(t,e,valid,stage,r,p.dt);
drift=nan(n,1);
for g=unique(seg(seg>0))'
    ix=find(seg==g); tq=t(ix)-r.frequencyWindow;
    ok=tq>=t(ix(1))-1e-10;
    if numel(ix)>1 && any(ok)
        jj=ix(ok); t0=max(tq(ok),t(ix(1)));
        drift(jj)=(u(jj)-interp1(t(ix),u(ix),t0,'linear'))/(2*pi*r.frequencyWindow);
    end
end
post=stage==3; fault=stage==2; ep=abs(e)*180/pi;
good=post & valid & isfinite(drift) & ep<=r.phaseBandDeg & abs(drift)<=r.frequencyBandHz;
% Keep phase-only recovery and frequency tolerance sensitivity separate.
[status,lock,reason]=GFL.revision_lock(t,post,v,pl,ep,drift,p,ta,r.frequencyBandHz);
[phaseOnly,~,~]=GFL.revision_lock(t,post,v,pl,ep,drift,p,ta,Inf);
[f05,~,~]=GFL.revision_lock(t,post,v,pl,ep,drift,p,ta,.05);
[f20,~,~]=GFL.revision_lock(t,post,v,pl,ep,drift,p,ta,.20);
[f50,~,~]=GFL.revision_lock(t,post,v,pl,ep,drift,p,ta,.50);
short=t<=ta+1.75+1e-9;
% Exact 1.75 s endpoint is available on the default 2 ms and 1 ms grids.
[short175,~,~]=GFL.revision_lock(t(short),post(short),v(short),pl(short),ep(short),drift(short),p,ta,r.frequencyBandHz);
% Old unwrapping reproduced only for comparison, including its topology jumps.
old=nan(n,1); legacy='UNKNOWN';
if all(legacyObs) && any(post)
    vp=unwrap(angle(v)); vp=vp+2*pi*round((pl(1)-vp(1))/(2*pi)); old=(pl-vp)*180/pi;
    ii=find(post); q=find(abs(old(ii))>p.fault.gflPLLTrackBandDeg,1,'last');
    if isempty(q), jj=ii(1); elseif q<numel(ii), jj=ii(q+1); else, jj=[]; end
    legacy='FAIL'; if ~isempty(jj)&&t(jj)-ta<=p.fault.gflPLLRecoveryDeadline+1e-9&&t(end)-t(jj)>=p.fault.gflPLLRecoveryDwell-1e-9, legacy='PASS'; end
end
[pc,pn,pcover]=GFL.revision_branch_summary(post,branch,historySeg,obs,amb);
[fc,~,fcover]=GFL.revision_branch_summary(fault,branch,historySeg,obs,amb);
slip='NO_OBSERVED_BRANCH_CHANGE';
if pc>0 || fc>0, slip='BRANCH_CHANGE_CANDIDATE'; end
if pcover<1 || (any(fault)&&fcover<1) || numel(unique(historySeg(post & historySeg>0)))>1 || numel(unique(historySeg(fault & historySeg>0)))>1
    slip='INCOMPLETE_PHASE_HISTORY';
end
% A change in branch of continuous relative phase is only a candidate. A
% principal-angle crossing or clearing jump alone is NOT a physical slip.
a=struct('bus',NaN,'rating',NaN,'status',status,'lock',lock,'tailWrapped',e(end)*180/pi,'tailUnwrapped',old(end),'tailDrift',drift(end), ...
    'maxPostWrapped',GFL.mech_max(ep(post)),'minPostV',GFL.mech_min(abs(v(post))),'postBranchChanges',pc,'postNetBranch',pn,'postCoverage',pcover,'faultBranchChanges',fc,'faultCoverage',fcover,'slipAssessment',slip,'legacy',legacy,'reason',reason,'maxPostDrift',GFL.mech_max(abs(drift(post))),'phaseOnly',phaseOnly,'freq05',f05,'freq20',f20,'freq50',f50,'short175',short175);
tr=table(t,t-ta,stage,abs(v),e*180/pi,old,drift,valid,good,historySeg,branch,amb,'VariableNames',{'Time_s','AfterClear_s','Stage','PCC_pu','Wrapped_deg','LegacyUnwrapped_deg','MeanFreqMismatch_Hz','LockVoltageValid','TrackingGood','PhaseSegment','BranchIndex','AmbiguousStep'});
end

function [status,lock,reason]=revision_lock(t,post,v,pl,ep,drift,p,ta,band)
% Check PLL deadline, dwell, phase, voltage and relative-frequency bounds.
r=p.rev; status='UNKNOWN'; lock=NaN; reason='Missing or incomplete post-fault evidence';
if isempty(t) || ~any(post) || t(end)<ta+p.fault.gflPLLRecoveryDeadline+p.fault.gflPLLRecoveryDwell-1e-8, return; end
valid=isfinite(v)&isfinite(pl)&abs(v)>=r.voltageMin;
if isinf(band), knownFreq=true(size(t)); freqOK=knownFreq;
else, knownFreq=isfinite(drift); freqOK=knownFreq&abs(drift)<=band; end
good=post&valid&isfinite(ep)&ep<=r.phaseBandDeg&freqOK;
ii=find(post); bad=find(~good(ii),1,'last');
if isempty(bad), j=ii(1); elseif bad<numel(ii), j=ii(bad+1); else, j=[]; end
if ~isempty(j)&&t(j)-ta<=p.fault.gflPLLRecoveryDeadline+1e-9&&t(end)-t(j)>=p.fault.gflPLLRecoveryDwell-1e-9
    status='PASS'; lock=t(j)-ta; reason='Tracking criterion recovered'; return
end
required=post&t>=ta+p.fault.gflPLLRecoveryDeadline-1e-9;
unknown=required&(~isfinite(v)|~isfinite(pl)|(valid&(~isfinite(ep)|~knownFreq)));
knownBad=required&isfinite(v)&isfinite(pl)&(abs(v)<r.voltageMin|(valid&isfinite(ep)&ep>r.phaseBandDeg)|(valid&knownFreq&~freqOK));
if any(knownBad), status='FAIL'; reason='Observed phase/frequency/voltage eligibility violation at or after deadline';
elseif any(unknown), status='UNKNOWN'; reason='Unobservable required tracking interval';
else, status='FAIL'; reason='Recovery deadline/dwell not satisfied'; end
end

function [u,b,s,amb]=revision_segments(t,e,valid,stage,r,dt)
% Unwrap only continuous, observable phase segments.
n=numel(t); u=nan(n,1); b=u; s=zeros(n,1); amb=false(n,1); g=0;
for k=1:n
    if ~valid(k), continue; end
    new=k==1;
    if k>1
        new=~valid(k-1)||stage(k)~=stage(k-1)||t(k)-t(k-1)>1.51*dt||t(k)<=t(k-1);
        if ~new
            de=angle(exp(1i*(e(k)-e(k-1))));
            if abs(de)>r.maxPhaseStepDeg*pi/180, new=true; amb(k)=true; end
        end
    end
    if new, g=g+1; u(k)=e(k); else, u(k)=u(k-1)+de; end
    s(k)=g; b(k)=round((u(k)-e(k))/(2*pi));
end
end

function [changes,net,coverage]=revision_branch_summary(mask,b,seg,obs,amb)
% Summarize branch-change candidates and observable coverage.
ix=find(mask); changes=0; net=0; coverage=NaN;
if isempty(ix), return; end
coverage=mean(obs(ix)&~amb(ix));
for g=unique(seg(ix))'
    if g==0, continue; end
    j=find(mask & seg==g); changes=changes+sum(abs(diff(b(j)))); net=net+b(j(end))-b(j(1));
end
end

end % methods
end % classdef
