classdef SG
% Synchronous machine: six-state model, GAST governor and isolated benchmark.
% Static methods; physical parameters use device pu unless noted.
methods (Static)

function p=sg_parameters(p)
% SG device parameters and the modified GAST governor.
% --- SG data -------------------------------------------------------------
p.H     = 4*ones(3,1);     % SG inertia constant (s)
p.Rsg   = .05;             % SG governor droop (5 %)
p.sgXdp = .169;            % SG transient reactance X'd (device pu)
p.sgD   = 5;               % provisional study damping (device pu); benchmark also tests .001

% --- GAST turbine and governor parameters (from the PSCAD model) ------------
p.GT1 = .01;               % governor first lag (s)
p.GT2 = .05;               % governor second lag (s)
p.GTfeedback = 2;          % temperature-feedback low-pass time constant (s)
p.GTturbine  = .5;         % turbine time constant after release (s)
p.GTstartup  = .005;       % turbine time constant before release (s)
p.GTreleasetime = 1.5;     % governor release time (s)
p.GKtemp    = 2;           % temperature-limit gain
p.GLoadMax  = 1;           % load-limit reference
p.GVmin     = .05;         % valve lower limit
p.GVmax     = 1;           % valve upper limit
p.GDturb    = .02;         % turbine speed-damping coefficient
p.outputIsTorque = true;   % GAST output is torque: Pm = Tm*speed

end

function x=sg_initial_state(n,p,i)
% Start governor states at initial device-base active power.
ratio=p.rating(i)/p.Sbase; pref=n.P0(i)/ratio;
assert(pref>=p.GVmin && pref<=p.GVmax,'SG P0 outside valve range.');
x=[n.delta0(i);p.ws;pref;pref;pref;pref];
end

function dx=sg_network_rhs(t,x,p,i,P0,Pe)
% Six SG states: [delta; omega(rad/s); x1; x2; xTemp; Tm].
% Pe and P0 are system pu; governor and damping are device pu.
ratio=p.rating(i)/p.Sbase;
w=x(2); opu=w/p.ws; dwp=opu-1;
[dgg,tm]=SG.gast_controls(x(3:6),opu,p,P0/ratio,t);
M=2*p.H(i)*ratio/p.ws;
Pm=ratio*tm;
if p.outputIsTorque, Pm=Pm*opu; end
dx=[w-p.ws; (Pm-Pe-p.sgD*ratio*dwp)/M; dgg];
end

function [dg, tm, valve, tempGate, droopCmd, loadGate] = gast_controls(g, opu, p, pref, t)
% Derivatives of the GAST governor and turbine states (device pu), following
% the PSCAD model.
%   g    = [x1; x2; xTemp; Tm]   governor / turbine states
%   opu  = rotor speed (pu)      pref = power set-point (pu)
%   t    = time; if omitted, the turbine constant after release is used.
% Signal flow:
%   droopCmd = pref - (speed-1)/R                     speed droop
%   tempGate = LoadMax + K*(LoadMax - xTemp)          temperature limit
%   loadGate = min(droopCmd, tempGate)                low-value gate
%   x1 --(hard limits Vmin/Vmax)--> valve --> x2 --> turbine --> Tm
if nargin < 5, t = Inf; end
if isfield(p,'sgReferenceGAST') && p.sgReferenceGAST
    [dg,tm,valve,tempGate,droopCmd,loadGate]=SG.reference_gast(g,opu,p,pref); return;
end
x1 = g(1);  x2 = g(2);  xTemp = g(3);  tm = g(4);
dwp = opu - 1;                                  % speed deviation (pu)

droopCmd = pref - dwp/p.Rsg;
tempGate = p.GLoadMax + p.GKtemp*(p.GLoadMax - xTemp);
loadGate = min(droopCmd, tempGate);
valve    = min(max(x1, p.GVmin), p.GVmax);      % valve position limits

% Turbine time constant: fast start-up value before the release time.
if t < p.GTreleasetime - 1e-12
    Tt = p.GTstartup;
else
    Tt = p.GTturbine;
end

dg = [(loadGate - x1)/p.GT1;                    % governor lag 1
      (valve - x2)/p.GT2;                       % governor lag 2
      (x2 - xTemp)/p.GTfeedback;                % temperature feedback
      (x2 - p.GDturb*dwp - tm)/Tt];             % turbine
end

function [dg,pm,valve,tempGate,droopCmd,loadGate]=reference_gast(g,opu,p,pref)
% Documented GAST: low-value gate, non-windup valve lag, power lag,
% exhaust-temperature feedback and direct speed damping at the output.
% g(4) is decoupled numerical padding (not a physical governor state).
w=opu-1; droopCmd=pref-w/p.Rsg;
tempGate=p.GLoadMax+p.GKtemp*(p.GLoadMax-g(3));
loadGate=min(droopCmd,tempGate);
valve=min(max(g(1),p.GVmin),p.GVmax);
dv=(loadGate-g(1))/p.GT1;
if (g(1)<=p.GVmin && dv<0) || (g(1)>=p.GVmax && dv>0), dv=0; end
% Outside the admissible range (numerical overshoot), force return inward.
if g(1)<p.GVmin, dv=max(dv,(p.GVmin-g(1))/p.GT1); end
if g(1)>p.GVmax, dv=min(dv,(p.GVmax-g(1))/p.GT1); end
pm=g(2)-p.GDturb*w;
dg=[dv;(valve-g(2))/p.GT2;(g(2)-g(3))/p.GTfeedback;100*(pref-g(4))];
end

function dz = isolated_sg_rhs(t, z, post, H, step, p, pref)
% Isolated SG on an ideal bus. State z = [speed_pu; x1; x2; xTemp; Tm].
% The electrical load is the preload, plus the step after the event.
[dg, tm] = SG.gast_controls(z(2:5), z(1), p, pref, t);

Pm = tm;                                        % GAST output -> torque Tm
if p.outputIsTorque, Pm = tm*z(1); end          % mechanical power = Tm*speed
Pe = pref + double(post)*step;                  % electrical load (pu)

dz = [(Pm - Pe - p.sgD*(z(1)-1))/(2*H);         % swing equation
      dg];                                      % governor/turbine states
end

end % methods
end % classdef
