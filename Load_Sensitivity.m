function results = Load_Sensitivity(options)
% LOAD_SENSITIVITY  Post-fault static load-model sensitivity for our 9-bus study.
% MATLAB R2020a+; MATPOWER and SG.m, GFM.m, GFL.m must be on the path.
% Does not change or call Main.m. Model/criterion functions copied from Main.m.
%
%   R = Load_Sensitivity(struct('ReferenceOnly',true,'SaveFile','Load_Reference.mat'));
%   R = Load_Sensitivity(struct('SaveFile','Load_Results.mat'));
%   R = Load_Sensitivity(struct('PostZFractions',[1 .5 0], ...
%       'PenetrationIDs',[1 12 14 17 19 23],'PlacementIDs',[], ...
%       'SaveFile','Load_Mixed_Results.mat'));
%
% PostZFractions: 1 = Z (baseline), 0 = PQ, 0.5 = half Z/half PQ.
% Pre-fault is always PQ; fault-on is always Z. Only post-fault static
% load composition changes. Both fractions are normalized to original
% power-flow voltage magnitude and complex demand. SG D=5 is unchanged.
% Default is FULL search; ReferenceOnly=true evaluates 100 ms only.
% UNKNOWN / no qualifying high-voltage root is not physical instability.
% The 0.65-pu PQ root eligibility floor and all baseline limits are retained.
% SaveFile must be a new MAT filename; saves after each completed case group.
% Individual trials are not checkpoints. No automatic Excel or plots.

if nargin<1 || isempty(options), options=struct(); end
assert(isstruct(options) && isscalar(options),'Options must be a scalar struct.');
defaults=struct('SaveFile','','KeepReferenceTraces',true,'ReferenceOnly',false, ...
    'RunChecks',true,'PostZFractions',[1 0], ...
    'PenetrationIDs',[1 12 14 17 19 23],'PlacementIDs',[], ...
    'CaseIDs',[]);
fields=fieldnames(options);
for k=1:numel(fields)
    assert(isfield(defaults,fields{k}) && ~strcmp(fields{k},'CaseIDs'), ...
        'Unknown option: %s',fields{k});
    defaults.(fields{k})=options.(fields{k});
end
options=defaults;
assert(isnumeric(options.PostZFractions)&&isreal(options.PostZFractions)&& ...
    isvector(options.PostZFractions)&&~isempty(options.PostZFractions)&& ...
    all(isfinite(options.PostZFractions(:)))&&all(options.PostZFractions(:)>=0 & options.PostZFractions(:)<=1), ...
    'PostZFractions must be finite numbers in [0,1].');
options.PostZFractions=unique(double(options.PostZFractions(:).'),'stable');
assert(numel(options.PostZFractions)>=2 && any(options.PostZFractions==1), ...
    'Include baseline fraction 1 and at least one alternate fraction.');
options.PenetrationIDs=load_validate_ids(options.PenetrationIDs,25);
options.PlacementIDs=load_validate_ids(options.PlacementIDs,18);
assert(~isempty(options.PenetrationIDs)||~isempty(options.PlacementIDs), ...
    'Select at least one original generation configuration.');
for name={'ReferenceOnly','KeepReferenceTraces','RunChecks'}
    v=options.(name{1}); assert(islogical(v)&&isscalar(v),'%s must be logical scalar.',name{1});
end
file=char(options.SaveFile);
if ~isempty(file)
    [folder,~,ext]=fileparts(file);
    assert(strcmpi(ext,'.mat'),'SaveFile must end in .mat.');
    assert(isempty(folder)||exist(folder,'dir')==7,'SaveFile folder must already exist.');
    assert(exist(file,'file')==0,'SaveFile already exists; choose a new filename.');
end
p=study_parameters(); p.modal=modal_settings();
p=baseline_profile(p,'LEGACY',p.sgD);
fault_clock('set',Inf);
clockCleanup=onCleanup(@()fault_clock('set',Inf)); %#ok<NASGU>
if options.RunChecks
    fprintf('\nRunning original controller, numerical and classification checks...\n');
    gfl_controller_checks(p); study_algorithm_checks(p); modal_selftests(p);
    testP=p; testP.dt=.002; revision_selftests(testP); integrated_selftests(p);
end
assert(exist('runpf','file')==2 && exist('makeYbus','file')==2 && ...
    exist('loadcase','file')==2 && exist('mpoption','file')==2 && ...
    exist('case9','file')==2,'MATPOWER case9 must be on the MATLAB path.');
p=source_matpower_pf(p);
if options.RunChecks, load_network_checks(p); end
results=struct('Study','load_sensitivity','Options',options,'Parameters',p);
tTotal=tic;
mode='FULL'; if options.ReferenceOnly, mode='REFERENCE'; end
S=struct(); S.Mode=mode; S.PostZFractions=options.PostZFractions;
S.Scope=['Fixed pre-fault PQ and fault-on Z; post-fault static Z/PQ fraction only. ', ...
    'Original dispatch and thresholds retained; no dynamic load restoration model.'];
S.Reference=table(); S.Bounds=table(); S.Modal=table(); S.Rankings=table();
S.Runs=struct('PostZFraction',{},'PostModel',{},'Penetration',{},'Placement',{});
for z=options.PostZFractions
    q=load_profile(p,z);
    assert(isequaln(rmfield(q,'fault'),rmfield(p,'fault')), ...
        'Unexpected non-load parameter change.');
    assert(isequaln(rmfield(q.fault,{'postLoadModel','postZFraction'}), ...
        rmfield(p.fault,'postLoadModel')),'Unexpected fault setting change.');
    model=load_stage_name(q);
    fprintf('\n========== LOAD SENSITIVITY | %s | Z fraction %.6g | %s ==========\n',model,z,mode);
    entry=struct('PostZFraction',z,'PostModel',model,'Penetration',[],'Placement',[]);
    S.Runs(end+1)=entry;
    for kind={'penetration','placement'}
        nm=kind{1}; opts=options;
        if strcmp(nm,'penetration'), opts.CaseIDs=options.PenetrationIDs; label='Penetration';
        else, opts.CaseIDs=options.PlacementIDs; label='Placement'; end
        if isempty(opts.CaseIDs), continue; end
        out=run_cases(q,nm,mode,opts);
        S.Runs(end).(label)=out;
        [F,B,M,K]=load_summary(out,z,model,label);
        S.Reference=load_append(S.Reference,F); S.Bounds=load_append(S.Bounds,B);
        S.Modal=load_append(S.Modal,M); S.Rankings=load_append(S.Rankings,K);
        results.LoadSensitivity=S;
        save_results(file,results);
    end
end
fprintf('\nModalComparable requires both pre/post locally asymptotic equilibria.\n');
fprintf('UNKNOWN and no high-voltage root are not confirmed physical instability.\n');
study_print_table('Load sensitivity reference (100 ms)',S.Reference);
if ~isempty(S.Bounds)
    B=S.Bounds(ismember(S.Bounds.Criterion,{'Sync','Strict','Relaxed','DynamicStrict','DynamicRelaxed'}),:);
    study_print_table('Load sensitivity clearing margins',B(:, ...
        {'PostZFraction','PostModel','Study','Case','Criterion','LastPass_ms','Upper_ms','SearchStatus','ModalComparable'}));
end
if ~isempty(S.Rankings), study_print_table('Load sensitivity placement rankings',S.Rankings); end
report_run_completed(tTotal);
end

function ids=load_validate_ids(ids,maxID)
assert(isnumeric(ids)&&isreal(ids)&&(isempty(ids)||isvector(ids))&& ...
    all(isfinite(ids(:)))&&all(ids(:)>=1&ids(:)<=maxID&ids(:)==fix(ids(:))), ...
    'Invalid original case IDs.');
ids=unique(double(ids(:).'),'stable');
end

function q=load_profile(p,z)
q=p; q.fault.postZFraction=z;
if z==1, q.fault.postLoadModel='Z';
elseif z==0, q.fault.postLoadModel='PQ';
else, q.fault.postLoadModel='MIXED'; end
end

function z=post_z_fraction(p)
switch upper(p.fault.postLoadModel)
    case 'Z', z=1;
    case 'PQ', z=0;
    case 'MIXED', z=p.fault.postZFraction;
        assert(isfinite(z)&&z>0&&z<1,'Mixed fraction must lie strictly between 0 and 1.');
    otherwise, error('Unknown post-fault load model.');
end
end

function s=load_stage_name(p)
z=post_z_fraction(p);
if z==1, s='POST_Z'; elseif z==0, s='POST_PQ'; else, s='POST_MIXED'; end
end

function load_network_checks(p)
% Verify endpoint and intermediate load partitions on all-SG and hybrid
% networks, including source admittances, exact unchanged pre/fault stages,
% nominal complex demand, and the matching modal stage name.
[~,plan]=integrated_plan(p);
for id=[1 19]
    [q,types]=case_parameters(p,plan,id,false);
    n0=mixed_make_network(q,types);
    base=fault_networks(n0,load_profile(q,1));
    purePQ=fault_networks(n0,load_profile(q,0));
    mid=fault_networks(n0,load_profile(q,.5));
    Yload=diag(conj(q.Sload)./abs(q.Vpf).^2);
    assert(isequaln(base.pre,purePQ.pre)&&isequaln(base.pre,mid.pre), ...
        'Pre-fault network changed.');
    assert(isequaln(base.flt,purePQ.flt)&&isequaln(base.flt,mid.flt), ...
        'Fault-on network changed.');
    tol=1e-10*max(1,norm(base.post.Ynn,inf));
    assert(norm(base.post.Ynn-purePQ.post.Ynn-Yload,inf)<tol, ...
        'Pure Z / PQ network endpoint mismatch.');
    assert(norm(mid.post.Ynn-purePQ.post.Ynn-.5*Yload,inf)<tol, ...
        'Mixed load admittance mismatch.');
    assert(base.post.linear&&~purePQ.post.linear&&~mid.post.linear, ...
        'Incorrect constant-impedance / nonlinear solver selection.');
    assert(base.post.pqFraction==0&&purePQ.post.pqFraction==1&&mid.post.pqFraction==.5);
    for z=[1 .5 0]
        a=load_profile(q,z); net=fault_networks(n0,a);
        % At original PF voltage, total nominal power is preserved.
        sz=conj(z*diag(Yload)).*abs(q.Vpf).^2;
        sp=net.post.pqFraction*q.Sload;
        assert(norm(sz+sp-q.Sload,inf)<1e-10,'Nominal load mismatch.');
        % Compare actual modeled load current at depressed voltage to analytic value.
        li=n0.loadIdx; vv=.8*q.Vpf(li);
        got=(net.post.Ynn(li,li)-purePQ.post.Ynn(li,li))*vv+conj(sp(li)./vv);
        want=conj(q.Sload(li).*(z*.8^2+(1-z))./vv);
        assert(norm(got-want,inf)<tol,'Mixed-load current mismatch.');
    end
end
assert(strcmp(load_stage_name(load_profile(p,1)),'POST_Z')&& ...
    strcmp(load_stage_name(load_profile(p,0)),'POST_PQ')&& ...
    strcmp(load_stage_name(load_profile(p,.5)),'POST_MIXED'));
fprintf('Load-model checks PASS: matched endpoints, load partition, unchanged pre/fault network, modal stage labels.\n');
end

function [F,B,M,K]=load_summary(out,z,model,label)
R=out.Pass_at_reference; M=out.Modal_All;
F=out.Reference_Frequency(:,{'Case','RoCoF_Hz_s','Nadir_Hz','Peak_Hz','Late1_Hz','MaxSep_deg','ModalGate','Damping'});
assert(isequal(F.Case,R.Case),'Reference table case mismatch.');
F.IBR_pct=R.IBR_pct; F.GFM_of_IBR_pct=R.GFM_of_IBR_pct;
if ismember('Assignment',R.Properties.VariableNames), F.Assignment=R.Assignment;
else, F.Assignment=repmat({'Uniform'},height(F),1); end
for name={'First','Multi','PLL175','Sync','Strict','Relaxed','Dynamic','DynamicStrict','DynamicRelaxed'}
    F.(name{1})=R.(name{1});
end
F.PreAlpha_per_s=nan(height(F),1); F.PostAlpha_per_s=nan(height(F),1);
F.PostEquilibrium_Hz=nan(height(F),1);
F.PreStatus=repmat({'UNKNOWN'},height(F),1); F.PostStatus=F.PreStatus;
for i=1:height(F)
    id=F.Case(i);
    pre=M(M.Case==id & strcmp(M.Stage,'PRE_PQ'),:);
    post=M(M.Case==id & strcmp(M.Stage,model),:);
    if height(pre)==1, F.PreAlpha_per_s(i)=pre.Alpha_per_s; F.PreStatus{i}=pre.Status{1}; end
    if height(post)==1
        F.PostAlpha_per_s(i)=post.Alpha_per_s; F.PostStatus{i}=post.Status{1};
        F.PostEquilibrium_Hz(i)=post.Equilibrium_Hz;
    end
end
F.ModalComparable=strcmp(F.PreStatus,'LOCALLY_ASYMPTOTIC') & strcmp(F.PostStatus,'LOCALLY_ASYMPTOTIC');
B=out.CCT_Bounds; B.ModalComparable=false(height(B),1);
for i=1:height(B)
    B.ModalComparable(i)=any(F.Case==B.Case(i)&F.ModalComparable);
end
K=table();
if isfield(out,'Ranking_Changes')
    K=out.Ranking_Changes; K.ModalComparable=false(height(K),1);
    for i=1:height(K)
        K.ModalComparable(i)=any(F.Case==K.CaseA(i)&F.ModalComparable) && ...
            any(F.Case==K.CaseB(i)&F.ModalComparable);
    end
    K=load_tag(K,z,model,label);
end
F=load_tag(F,z,model,label); B=load_tag(B,z,model,label); M=load_tag(M,z,model,label);
end

function T=load_tag(T,z,model,label)
T=addvars(T,repmat(z,height(T),1),repmat({model},height(T),1), ...
    repmat({label},height(T),1),'Before',1, ...
    'NewVariableNames',{'PostZFraction','PostModel','Study'});
end

function A=load_append(A,B)
if isempty(B), return; end
if isempty(A), A=B; else, A=[A;B]; end
end

% =========================================================================
% 1. Entry point, settings and study orchestration
% =========================================================================

function p = study_parameters()
% Single source of truth for active study settings. Device model parameters
% live in SG.m, GFM.m and GFL.m. All power-network quantities use system pu;
% controller states use device pu unless explicitly documented otherwise.

% System and per-unit bases.
p.f0=60;                           % nominal frequency (Hz)
p.ws=2*pi*p.f0;                    % nominal angular frequency (rad/s)
p.Sbase=100;                       % system power base (MVA)
p.ng=3; p.nb=9;                    % original source positions and buses
p.rating=200*ones(3,1);            % original rating per source bus (MVA)
p=SG.sg_parameters(p);
p=GFM.gfm_base_parameters(p);
p.rg=GFM.gfm_parameters(p);
p.gfl=GFL.gfl_parameters(p);

% Isolated-device and intact-network load-step benchmarks.
p.isolatedStepMW=10;
p.isolatedStepDevicePU=10/200;      % benchmark also tests 0.10 device pu
p.isolatedPreloadDevicePU=.50;
p.eventSingle=5; p.endSingle=25;  % seconds
p.eventNet=5;
p.stepIdx=5;                       % MATPOWER bus 5 (Kenyon bus 6)
p.stepP_MW=31.5; p.stepQ_Mvar=11.5;
p.Sincrement=(p.stepP_MW+1i*p.stepQ_Mvar)/p.Sbase;

% Network root selection and numerical integration.
p.dt=.002;                        % output interval (s)
p.loadTol=2e-10;                   % constant-PQ nonlinear residual tolerance
p.mixedVoltageRootFloor=.65;        % minimum accepted load-bus voltage (pu)
p.options=odeset('RelTol',1e-8,'AbsTol',1e-10,'MaxStep',.002);
p.fault.options=p.options;
p.requireLimiterConvergence=true;  % failed numerical solve -> UNKNOWN
p.sweep.trialTimeLimit=600;         % wall-clock cap per integration (s)
p.fault.trialTimeLimit=p.sweep.trialTimeLimit;

% Three-stage disturbance: intact PQ, fault Z, line-tripped post-fault Z.
p.fault.bus=8;
p.fault.tripFrom=8; p.fault.tripTo=9;
p.fault.Zf=1e-4i;                  % nearly bolted fault, system pu
p.fault.tStart=p.eventNet;          % fault inception at 5 s
p.fault.tClear=.10;                 % reference duration (s)
p.fault.postLoadModel='Z';          % inherited assumption; not universal
p.fault.angleLimitDeg=180;          % study-specific pairwise-angle screen
p.fault.runawayDeg=Inf;              % do not relabel numerical stops as failure
p.fault.firstSwingHorizon=2;        % seconds after clearing
p.fault.multiSwingHorizon=10;
p.fault.settleDeg=.5;               % first-swing late-rise fallback (deg)
p.fault.turnbackDeg=2;              % turnback from running maximum (deg)
p.fault.cctMax=1.0;                 % maximum sampled clearing duration (s)

% Uniform capacity allocation and full-range clearing search.
p.sweep.ibr=[0 .2 .4 .6 .8 1];
p.sweep.gfmFrac=[0 .25 .5 .75 1];
p.sweep.scanStep=.01;               % 10 ms coarse sampling
p.sweep.tol=.001;                   % 1 ms boundary refinement
p.sweep.scanAll=true;               % preserve sampled re-entry windows
p.sweep.freqHorizon=20;             % post-clear assessment duration (s)
p.sweep.rocofWindow=.5;              % rolling post-clear RoCoF window (s)

% Frequency screens inherited from the original study. Thresholds are
% study assumptions inspired by protection/withstand references, including
% draft material; do not interpret them as certified grid-code compliance.
% Original source notes: EirGrid MPID229 (1 Hz/s), ENTSO-E withstand (2 Hz/s,
% cited secondarily), NERC PRC-006-SERC (59.3 Hz), and a 2009 PRC-006-1 draft
% (58.5/61.8 Hz). Their applicability needs separate literature justification.
p.sweep.sets(1)=struct('name','strict','rocofPost',1.0, ...
    'nadir',59.3,'peak',61.8,'finalDev',.7);
p.sweep.sets(2)=struct('name','relaxed','rocofPost',2.0, ...
    'nadir',58.5,'peak',61.8,'finalDev',.7);

% PLL recovery assessment. The 200-degree abort applies only to the
% independent short PLL trajectory and produces UNKNOWN, not PLL FAIL.
p.sweep.pllVoltageFloor=1e-6;
p.fault.gflPLLRecoveryDeadline=1.5;
p.fault.gflPLLRecoveryDwell=.20;
p.fault.gflPLLTrackBandDeg=10;       % legacy diagnostic only
p.fault.gflAbortSepDeg=200;
assert(abs(1.75/p.dt-round(1.75/p.dt))<1e-8,'dt must divide 1.75 s.');
end

function r=revised_settings()
% Study-specific PLL tracking and damping thresholds.
r.phaseBandDeg=10;          % same tracking band as original
r.frequencyBandHz=.10;     % provisional mean local phase-drift tolerance
r.frequencyWindow=.05;      % 50 ms causal local relative-frequency window
r.historyVoltageMin=.20;     % provisional diagnostic phase-history floor
r.voltageMin=.60;            % full PLL activation in this model, NOT a voltage grid code
r.maxPhaseStepDeg=90;        % mark ambiguous intersample phase increments
r.dampWindow=5;              % fixed 5 s blocks, start 5 s after clearing
r.angleFloorDeg=.5;          % peak-to-peak amplitude screening floor
r.freqFloorHz=.02;
r.growthRatio=1.10;          % last/first amplitude, with middle-window consistency
r.decayRatio=.80;
r.trendSlack=.05;
end

function m=modal_settings()
% Numerical tolerances for equilibrium, Jacobian and eigenvalue reliability.
m.eqTol=1e-9; m.eqMaxIter=70;
m.fdSteps=[1e-4 1e-5 1e-6]; % dimensionless, in scaled state coordinates
m.jacTol=5e-3; m.directionTol=5e-3;
m.eigAbsTol=1e-4; m.eigRelTol=1e-5; m.zeroBand=1e-4;
m.eigCondMax=1e8; m.eigResidualTol=1e-8;
end

function q=baseline_profile(p,name,D)
% Select the original governor profile and SG damping setting.
q=p; q.sgD=D; q.sgReferenceGAST=~strcmp(name,'LEGACY');
if q.sgReferenceGAST, q.outputIsTorque=false; end
switch name
    case 'LEGACY' % original parameters unchanged
    case 'GAST_ANDES' % ANDES documented defaults; turbine and generator bases assumed equal
        q.Rsg=.05; q.GT1=.1; q.GT2=.2; q.GTfeedback=10;
        q.GLoadMax=1; q.GKtemp=5; q.GVmin=0; q.GVmax=1.2; q.GDturb=0;
    case 'GAST_STEPSS' % documented STEPSS example data (not calibrated plant data)
        q.Rsg=.05; q.GT1=.4; q.GT2=.1; q.GTfeedback=3;
        q.GLoadMax=1; q.GKtemp=2.5; q.GVmin=0; q.GVmax=1.05; q.GDturb=0;
    case 'GAST_MATCHED' % structure-only diagnostic; approximately matched main lag times
        q.GT1=p.GT1; q.GT2=p.GTturbine;
    otherwise, error('Unknown governor profile');
end
q.rev=revised_settings();
end

function p = source_matpower_pf(p)
% Build the default MATPOWER case9 network, solve
% the AC power flow with MATPOWER and store Ybus, bus voltages and powers.
% -------------------------------------------------------------------------
% DEFAULT MATPOWER case9 DATA (values as shipped; nothing is overwritten)
% System base: baseMVA = 100.  All R, X, B are per unit on this base.
% Values below are the case9 data as printed with PYPOWER (same dataset).
% -------------------------------------------------------------------------
%
% BUS DATA (mpc.bus).  Type: 3 = REF (slack), 2 = PV, 1 = PQ
%   Every bus: Gs = 0, Bs = 0, area = 1, Vm = 1, Va = 0, baseKV = 345,
%   zone = 1, Vmax = 1.1, Vmin = 0.9
%
%   Bus  Type   Pd (MW)   Qd (MVAr)   Role
%     1     3         0           0   G1 generator bus (slack)
%     2     2         0           0   G2 generator bus (PV)
%     3     2         0           0   G3 generator bus (PV)
%     4     1         0           0   network side of G1 transformer
%     5     1        90          30   LOAD bus (step load is applied here)
%     6     1         0           0   network side of G3 transformer
%     7     1       100          35   LOAD bus
%     8     1         0           0   network side of G2 transformer
%     9     1       125          50   LOAD bus
%
% GENERATOR DATA (mpc.gen)
%   Every generator: Qmax = 300, Qmin = -300, Mbase = 100, status = 1, Vg = 1
%
%   Bus   Pg (MW)   Pmax   Pmin
%     1         0    250     10
%     2       163    300     10
%     3        85    270     10
%   (Bus 1 is the slack bus, so its Pg = 0 is only a start value; the
%    power flow sets it.)
%
% BRANCH DATA (mpc.branch), per unit on 100 MVA.  tap = 0 (treated as 1),
% shift = 0, status = 1 for every branch.
%
%   From  To   R         X         B        rateA (MVA)   Element
%      1   4   0         0.0576    0        250           transformer
%      4   5   0.017     0.092     0.158    250           line
%      5   6   0.039     0.17      0.358    150           line
%      3   6   0         0.0586    0        300           transformer
%      6   7   0.0119    0.1008    0.209    150           line
%      7   8   0.0085    0.072     0.149    250           line
%      8   2   0         0.0625    0        250           transformer
%      8   9   0.032     0.161     0.306    250           line
%      9   4   0.01      0.085     0.176    250           line
%
% KENYON (PSCAD) BUS NUMBER <-> MATPOWER BUS NUMBER (same physical bus)
%   PSCAD    1  2  3  4  6  9  8  7  5
%   MATPOWER 1  2  3  4  5  6  7  8  9
%   The load step is applied at MATPOWER bus 5 (= Kenyon bus 6, 90 MW + j30 Mvar).
%   Branch R, X, B are NOT replaced with PSCAD values in this file.
% -------------------------------------------------------------------------
mpc = loadcase('case9');
assert(mpc.baseMVA == 100 && size(mpc.gen,1) == 3 && size(mpc.bus,1) == 9);

% Default MATPOWER case9 branch data (R, X, B) is used unchanged.

% AC power flow.
res = runpf(mpc, mpoption('verbose',0, 'out.all',0));
assert(res.success, 'Source-matched AC power flow failed.');

p.genbus = res.gen(:,1);                                   % generator buses
p.Ybus   = makeYbus(res);                                  % bus admittance
p.Vpf    = res.bus(:,8).*exp(1i*pi/180*res.bus(:,9));      % bus voltages
p.Sload  = (res.bus(:,3) + 1i*res.bus(:,4))/p.Sbase;       % loads (pu)
p.Sgen   = (res.gen(:,2) + 1i*res.gen(:,3))/p.Sbase;       % generation (pu)

% Bus admittance after the faulted line is tripped (used by the fault study).
kTrip = find(res.branch(:,1) == p.fault.tripFrom & ...
             res.branch(:,2) == p.fault.tripTo);
assert(numel(kTrip) == 1, 'Line to be tripped not found in case9.');
mpcPost = res;
mpcPost.branch(kTrip,11) = 0;                              % BR_STATUS = 0
p.YbusPost   = makeYbus(mpcPost);
p.tripBranch = kTrip;
assert(abs(res.bus(5,3)-90) < 1e-9 && abs(res.bus(5,4)-30) < 1e-9);
assert(isequal(p.genbus, [1;2;3]));

fprintf('POWER BASES: 100 MVA system, 200 MVA/device.\n');
end

function save_results(file,results)
% One optional flat MAT file, updated only after a completed study.
if isempty(file), return; end
try
    save(file,'results','-v7.3');
    fprintf('Saved study results: %s\n',file);
catch ME
    warning('Research:SaveFailed','Could not save %s: %s. Results remain in memory.',file,ME.message);
end
end

function out=share_benchmark(options)
% Original Kenyon comparison: same two step magnitudes and damping settings.
p=study_parameters(); p.modal=modal_settings(); p=source_matpower_pf(p);
tracesII=cell(20,1); tracesVI=cell(8,1);
% Published Table II rows: four SG inertias, one GFM. H for GFM is our
% virtual inertia, not the mechanical inertia in the reference paper.
refII=[.48 59.77 59.85;.63 59.73 59.85;.95 59.67 59.85;1.90 59.52 59.85;1.50 59.85 59.85];
refVI=[4 .50 59.72 .363;2.6 .73 59.76 .528;1.3 1.12 59.79 .842;0 1.61 59.83 .919];
H=[4 3 2 1 NaN]; labels={'SG H=4','SG H=3','SG H=2','SG H=1','GFM'};
assign={'SG/SG/SG','GFM/SG/SG','GFM/GFM/SG','GFM/GFM/GFM'};
I=cell(0,16); N=cell(0,17); % explicit row widths checked below
for D=[.001 5]
    q=baseline_profile(p,'LEGACY',D);
    for step=[.05 .10]
        for j=1:5
            isGFM=j==5; qi=q; qi.isolatedStepDevicePU=step;
            qi.isolatedStepMW=step*qi.rating(1); h=H(j);
            if isGFM, h=0; end % run_isolated_gast ignores H for GFM
            r=NaN; n=NaN; fEnd=NaN; status='COMPLETED';
            try
                [t,f]=run_isolated_gast(qi,isGFM,h,step);
                assert(t(end)>=qi.endSingle-1e-8,'Incomplete isolated trajectory');
                z=metrics(t,f,qi.eventSingle,.1); r=z.rocof; n=z.nadir; fEnd=z.final;
                if options.KeepReferenceTraces, tracesII{size(I,1)+1}=struct('t',t,'f',f); end
            catch ME
                status=['UNKNOWN: ' ME.message];
            end
            scope='Historical 10 MW / 200 MVA'; if step==.1, scope='Paper-stated 0.1 device pu'; end
            I(end+1,:)={D,labels{j},H(j),step,qi.isolatedStepMW,refII(j,1),r,100*(r/refII(j,1)-1),refII(j,2),n,n-refII(j,2),refII(j,3),fEnd,fEnd-refII(j,3),status,scope}; %#ok<AGROW>
        end
    end
    for j=1:4
        types=[3*ones(1,j-1) ones(1,4-j)]';
        r=NaN; n=NaN; fEnd=NaN; fr=NaN; gr=NaN; r2=NaN; status='COMPLETED';
        try
            [t,f,uf]=baseline_network_step(q,types); z=metrics(t,f,q.eventNet,.1);
            r=z.rocof; n=z.nadir; fEnd=z.final;
            [fr,gr,r2]=baseline_average_mode(t-q.eventNet,f);
            if options.KeepReferenceTraces, tracesVI{size(N,1)+1}=struct('t',t,'f',f,'unitFrequency',uf); end
        catch ME
            status=['UNKNOWN: ' ME.message]; fault_clock('set',Inf);
        end
        N(end+1,:)={D,char(64+j),assign{j},refVI(j,1),refVI(j,2),r,100*(r/refVI(j,2)-1),refVI(j,3),n,n-refVI(j,3),refVI(j,4),NaN,fEnd,fr,gr,r2,status}; %#ok<AGROW>
    end
end
TI=cell2table(I,'VariableNames',{'SG_D_Setting','Device','SG_H_s','Step_device_pu','Step_MW','Kenyon_RoCoF_Hz_s','Model_RoCoF_Hz_s','RoCoFError_pct','Kenyon_Nadir_Hz','Model_Nadir_Hz','NadirError_Hz','Kenyon_Final_Hz','Model_Final_Hz','FinalError_Hz','Status','StepScope'});
TN=cell2table(N,'VariableNames',{'SG_D_Setting','Scenario','Assignment','Kenyon_Mechanical_H_s','Kenyon_RoCoF_Hz_s','Model_RoCoF_Hz_s','RoCoFError_pct','Kenyon_Nadir_Hz','Model_Nadir_Hz','NadirError_Hz','Kenyon_ResponseDamping','Model_ComparableDamping','Model_Final_Hz','EnvelopeFit_Hz','EnvelopeFitReal_per_s','EnvelopeFitR2','Status'});
assert(height(TI)==20 && height(TN)==8,'Unexpected benchmark table size');
ST=cell2table({ ...
 'Source','Kenyon et al. arXiv:2102.12332v4, Tables II and VI'; ...
 'Paper URL','https://arxiv.org/html/2102.12332v4'; ...
 'Journal DOI','10.1109/JSYST.2023.3257284'; ...
 'Damping settings','Legacy 0.001 and provisional 5; neither calibrated here'; ...
 'GFM model','VSM with virtual inertia, unlike paper multi-loop droop GFM; SG D setting does not affect isolated GFM or all-GFM case'; ...
 'Table II step','Paper states 0.1 pu; earlier model used 10 MW = 0.05 device pu. Both reported without choosing a match'; ...
 'Table VI step','31.5 MW + 11.5 MVAr at MATPOWER bus 5 (paper bus 6)'; ...
 'Network','Default MATPOWER case9, not paper PSCAD network data'; ...
 'Frequency metric','100 ms rolling RoCoF, post-step nadir, final 1 s mean'; ...
 'Damping','Published response damping shown; comparable model value not estimated. Envelope fit is descriptive only'; ...
 'Validation scope','Numerical benchmark comparison, not independent fault/EMT or hardware validation'}, ...
 'VariableNames',{'Setting','Value'});
study_print_table('Kenyon Table II',TI);
study_print_table('Kenyon Table VI',TN);
out=struct('TableII',TI,'TableVI',TN,'Settings',ST,'TracesII',{tracesII},'TracesVI',{tracesVI});
end

function out=run_cases(p,kind,mode,options)
% Generate the original case IDs; run references first, then clearing search.
isPlacement=strcmp(kind,'placement');
if isPlacement
    [T,plan]=placement_plan(p);
    placement_checks(p,T,plan);
else
    [T,plan]=integrated_plan(p);
end
ids=T.Case(:)';
if ~isempty(options.CaseIDs)
    assert(isnumeric(options.CaseIDs) && all(ismember(options.CaseIDs,ids)), ...
        'CaseIDs must be valid original integer case IDs.');
    ids=intersect(ids,options.CaseIDs,'stable');
    ids=ids(:)';
end
% Each row contains cache, modal results, eigenvalues, setup error, completion
% flag and boundary rows. Caches share all clearing probes across criteria.
states=cell(height(T),6); traces=cell(height(T),1);
cfg=struct('shortFallback',true);
for id=ids
    report_case_heading(T,id,'REFERENCE FAULT',p.fault.tClear);
    [q,types]=case_parameters(p,plan,id,isPlacement);
    [M,E]=integrated_modal(q,types,id); gate=integrated_modal_gate(M);
    cache=containers.Map('KeyType','char','ValueType','any'); prep='';
    key=sweep_key('All',p.fault.tClear);
    try
        [pre,nets,pos]=fault_setup(q,types);
        [Pe0,V0,ok0]=mixed_electrical_power(pre.x(1,:)',false,nets.pre,q,pos);
        assert(ok0 && max(abs(V0-q.Vpf))<1e-6 && ...
            max(abs(Pe0-nets.pre.P0))<1e-6,'Initial equilibrium check failed');
        [~,trace]=evaluate_trial(pre,nets,q,types,pos,p.fault.tClear, ...
            'Sync',cache,gate,cfg,id,options.KeepReferenceTraces);
        traces{id}=trace;
    catch ME
        prep=ME.message;
        c=integrated_unknown(p.fault.tClear,nnz(types==4),prep);
        c.modal=gate; cache(key)=c;
    end
    states(id,:)={cache,M,E,prep,false,cell(0,12)};
    c=cache(key); report_progress_header(); integrated_print(c); report_reference_metrics(c);
end
if strcmp(mode,'FULL')
    fprintf('\n========== FULL CLEARING-TIME SEARCH ==========\n');
    for id=ids
        [cache,M,E,prep,~,~]=deal(states{id,:});
        [q,types]=case_parameters(p,plan,id,isPlacement);
        gate=integrated_modal_gate(M); names=integrated_names();
        report_case_heading(T,id,'CLEARING-TIME SEARCH',NaN);
        fprintf('  Modal gate: %s\n',gate); report_progress_header();
        if isempty(prep)
            try, [pre,nets,pos]=fault_setup(q,types); catch ME, prep=ME.message; end
        end
        B=cell(0,12);
        if ~isempty(prep)
            for j=1:numel(names)
                b=sweep_blank_boundary('UNKNOWN_PREFAULT'); b.note=prep;
                if strcmp(names{j},'PLL175') && ~any(types==4), b=sweep_blank_boundary('N/A'); end
                B(end+1,:)=integrated_boundrow(id,names{j},b); %#ok<AGROW>
            end
        else
            % Reconcile every criterion against the union of sampled durations.
            % A later passing island or numerical UNKNOWN is never discarded.
            while true
                k=keys(cache); grid=zeros(1,numel(k));
                for j=1:numel(k), c=cache(k{j}); grid(j)=c.tc; end
                old=cache.Count; B=cell(0,12);
                for j=1:numel(names)
                    name=names{j};
                    if strcmp(name,'PLL175') && ~any(types==4)
                        b=sweep_blank_boundary('N/A');
                    else
                        fun=@(tc)evaluate_trial(pre,nets,q,types,pos,tc,name,cache,gate,cfg,id,false);
                        b=sweep_boundary(fun,q,q.sweep.tol,grid);
                    end
                    B(end+1,:)=integrated_boundrow(id,name,b); %#ok<AGROW>
                end
                if cache.Count==old, break; end
            end
        end
        states(id,:)={cache,M,E,prep,true,B};
        report_boundaries(B);
    end
end
out=collect_results(p,T,states,ids,isPlacement,strcmp(mode,'FULL'));
out.ReferenceTraces=traces(ids);
out.TraceCaseIDs=ids(:);
end

function [q,types]=case_parameters(p,plan,id,isPlacement)
% Placement keeps one 200 MVA source per bus. Penetration splits every bus.
if isPlacement
    q=p; types=plan(id,:)';
else
    [q,types]=expand_units(p,repmat(plan(id,:),p.ng,1),[1 3 4]);
end
end

function [T,shares]=integrated_plan(p)
% Build the 25 original uniform capacity/dispatch compositions.
shares=[]; cases=cell(0,8); id=0;
for ib=sort(unique(p.sweep.ibr(:)))'
    for gf=sort(unique(p.sweep.gfmFrac(:)))'
        if (ib==0 && gf>0)||(ib==1 && gf==0), continue; end
        id=id+1; sh=[1-ib ib*gf ib*(1-gf)]; shares(id,:)=sh; %#ok<AGROW>
        cases(end+1,:)={id,100*ib,100*gf,100*sh(1),100*sh(2),100*sh(3),3*nnz(sh>1e-9),3*double(sh(3)>1e-9)}; %#ok<AGROW>
    end
end
assert(id==25 && norm(shares(12,:)-[.4 0 .6],inf)<1e-8 && norm(shares(18,:)-[.2 .2 .6],inf)<1e-8);
T=cell2table(cases,'VariableNames',{'Case','IBR_pct','GFM_of_IBR_pct','SG_pct','GFM_pct','GFL_pct','Units','GFLUnits'});
end

function [T,A]=placement_plan(p)
% Generate the 18 unique original bus assignments.
mixes={[1 1 3],[1 1 4],[1 3 3],[1 4 4],[1 3 4]};
labels={'SG','unused','GFM','GFL'}; A=zeros(0,3); rows=cell(0,19);
assert(isequal(p.genbus(:)',[1 2 3]) && all(abs(p.rating-200)<1e-9),'Expected original three generator buses and ratings');
for g=1:numel(mixes)
    a=unique(perms(mixes{g}),'rows');
    mix=strjoin(labels(mixes{g}),'/');
    for k=1:size(a,1)
        t=a(k,:); id=size(A,1)+1; A(end+1,:)=t; %#ok<AGROW>
        sh=100*[nnz(t==1),nnz(t==3),nnz(t==4)]/3;
        pg=real(p.Sgen(:))*p.Sbase; qg=imag(p.Sgen(:))*p.Sbase;
        rows(end+1,:)={id,g,mix,strjoin(labels(t),'/'),labels{t(1)},labels{t(2)},labels{t(3)},100-sh(1),100*sh(2)/(sh(2)+sh(3)),sh(1),sh(2),sh(3),3,nnz(t==4),sum(pg(t(:)==1)),sum(pg(t(:)==3)),sum(pg(t(:)==4)),sum(qg(t(:)==3)),sum(qg(t(:)==4))}; %#ok<AGROW>
    end
end
T=cell2table(rows,'VariableNames',{'Case','MixID','Mix','Assignment','Bus1','Bus2','Bus3','IBR_pct','GFM_of_IBR_pct','SG_pct','GFM_pct','GFL_pct','Units','GFLUnits','SG_Dispatch_MW','GFM_Dispatch_MW','GFL_Dispatch_MW','GFM_Dispatch_Mvar','GFL_Dispatch_Mvar'});
end

function placement_checks(p,T,A)
% Placement checks.
assert(height(T)==18 && size(unique(A,'rows'),1)==18);
assert(isequal(accumarray(T.MixID,1)',[3 3 3 3 6]));
assert(all(abs(T.SG_pct+T.GFM_pct+T.GFL_pct-100)<1e-9));
assert(all(abs(T.SG_Dispatch_MW+T.GFM_Dispatch_MW+T.GFL_Dispatch_MW-sum(real(p.Sgen))*p.Sbase)<1e-8));
assert(all(any(A~=4,2)));
assert(strcmp(placement_order(100,101,102,103),'B_HIGHER'));
assert(strcmp(placement_order(100,102,101,103),'OVERLAP_OR_TIE'));
assert(strcmp(placement_order(NaN,NaN,101,103),'NOT_COMPARABLE'));
study_sheet(p,'Placement_Checks',table({'18 unique placements';'Mix counts 3/3/3/3/6';'Capacity and dispatch conservation';'Grid-forming source present';'Interval ranking tests'},repmat({'PASS'},5,1),'VariableNames',{'Check','Status'}),true);
D=table(p.genbus(:),p.rating(:),real(p.Sgen(:))*p.Sbase,imag(p.Sgen(:))*p.Sbase,'VariableNames',{'Bus','Rating_MVA','Fixed_P_MW','Fixed_Q_Mvar'});
study_sheet(p,'Fixed_Bus_Dispatch',D,true);
end

function [p2, types] = expand_units(p, share, colTypes)
% Split the device at every generator bus into parallel units.
%   share    : p.ng x nCol matrix. share(i,c) is the fraction of bus i's rating
%              (and of its MATPOWER power set-point) that is given to column c.
%              Every row must sum to 1.
%   colTypes : source type of each column (default [1 3 4] = SG, GFM, GFL).
% Units with a zero share are left out. The result p2 is p with the per-unit
% arrays (genbus, rating, H, Sgen, ng) rebuilt, and types is the matching
% type vector. The network, the loads and the power flow are not changed.
% Parallel units at one bus start from the same internal EMF and angle,
% because rating and set-point are scaled by the same share.
if nargin < 3, colTypes = [1 3 4]; end
assert(size(share,1) == p.ng && size(share,2) == numel(colTypes), ...
       'share has the wrong size.');
assert(all(abs(sum(share,2) - 1) < 1e-9), 'Each row of share must sum to 1.');
gb = [];  rt = [];  H = [];  Sg = [];  types = [];
for i = 1:p.ng
    for c = 1:numel(colTypes)
        if share(i,c) > 1e-9
            gb(end+1,1)    = p.genbus(i);            %#ok<AGROW>
            rt(end+1,1)    = p.rating(i)*share(i,c); %#ok<AGROW>
            H(end+1,1)     = p.H(i);                 %#ok<AGROW>
            Sg(end+1,1)    = p.Sgen(i)*share(i,c);   %#ok<AGROW>
            types(end+1,1) = colTypes(c);            %#ok<AGROW>
        end
    end
end
p2 = p;
p2.genbus = gb;  p2.rating = rt;  p2.H = H;  p2.Sgen = Sg;  p2.ng = numel(gb);
end

function out=placement_case23(p)
% Targeted independent check of the uniform penetration case 23.
% Separate diagnostic, original uniform 0/50/50 penetration C23, NOT placement P23.
% Original 39.375 ms strict PASS at 2 ms output, FAIL at 1 ms output.
fprintf('\nLOCAL VERIFICATION | Penetration 23 | IBR 100%% | GFM within IBR 50%% | Total SG/GFM/GFL 0/50/50%%\n');
report_progress_header();
q=p; [q,types]=expand_units(q,repmat([0 .5 .5],q.ng,1),[1 3 4]);
cfg=struct('shortFallback',true);
[mm,~]=integrated_modal(q,types,23); gate=integrated_modal_gate(mm);
rows=cell(0,9); trans=cell(0,6); fineGrid=[];
for j=1:2
    if j==1,profile='TIGHT20';dt=.001;rel=1e-9;ab=1e-11;grid=unique([0:5:35,35:.25:40,39.375]);else,profile='FINE20';dt=.0005;rel=1e-10;ab=1e-12;grid=unique([0,35,39.375,40,fineGrid]);end
    z=q;z.dt=dt;z.options=odeset(z.options,'RelTol',rel,'AbsTol',ab,'MaxStep',dt);z.fault.options=odeset(z.fault.options,'RelTol',rel,'AbsTol',ab,'MaxStep',dt);
    cache=containers.Map('KeyType','char','ValueType','any');
    [pre,nets,pos]=fault_setup(z,types);
    fun=@(ms)evaluate_trial(pre,nets,z,types,pos,ms/1000,'Strict',cache,gate,cfg,23,false);
    for ms=grid,fun(ms);end
    % Refine all sampled confirmed transitions within this local diagnostic.
    kk=keys(cache);cs=values(cache,kk);ms=cellfun(@(c)c.tc*1000,cs);[ms,ord]=sort(ms);cs=cs(ord);
    for k=1:numel(ms)-1
        a=cs{k}.Strict.v;b=cs{k+1}.Strict.v;
        if isnan(a)||isnan(b)||a==b,continue;end
        lo=ms(k);hi=ms(k+1);
        while hi-lo>.1+1e-10
            mid=(lo+hi)/2;e=fun(mid);if isnan(e.v),break;elseif e.v==a,lo=mid;else,hi=mid;end
        end
        if j==1,fineGrid=[fineGrid,lo,hi,max(0,lo-.25),min(40,hi+.25)];end %#ok<AGROW>
    end
    kk=keys(cache);cs=values(cache,kk);ms=cellfun(@(c)c.tc*1000,cs);[ms,ord]=sort(ms);cs=cs(ord);
    for k=1:numel(ms)
        c=cs{k};rows(end+1,:)={profile,ms(k),sweep_ref_label(c.Strict),sweep_ref_label(c.DynamicStrict),sweep_ref_label(c.Sync),c.m.rocof,c.m.final,c.reason,'Uniform penetration C23 only'}; %#ok<AGROW>
        if k<numel(ms)
            a=sweep_ref_label(c.Strict);b=sweep_ref_label(cs{k+1}.Strict);
            if ~strcmp(a,b),trans(end+1,:)={profile,ms(k),a,ms(k+1),b,ms(k+1)-ms(k)};end %#ok<AGROW>
        end
    end
end
out.Trials=cell2table(rows,'VariableNames',{'Profile','Clearing_ms','Strict','DynamicStrict','Sync','RoCoF_Hz_s','Late_Hz','Reason','Scope'});
out.Transitions=cell2table(trans,'VariableNames',{'Profile','Left_ms','LeftDecision','Right_ms','RightDecision','Width_ms'});
study_print_table('C23 local transitions',out.Transitions);
fprintf('Penetration 23 (100%% IBR, 50%% GFM within IBR): local diagnostic only; original global sweep is retained.\n');
end

% =========================================================================
% 2. Common electrical network and initialization
% =========================================================================

function [Pe, Qe, Im] = source_pq(V, I, E, types, p)
% Electrical power and current magnitude of the three sources.
%   SG      : Pe at the internal EMF (behind X'd), E*conj(I)
%   GFM/GFL : Pe at the converter terminal, V*conj(I)
%   Qe      : reactive power at the terminal
%   Im      : current magnitude in device pu
b = p.genbus(:);
ratio = p.rating(:)/p.Sbase;
types = types(:);
Vb = V(b);  I = I(:);  E = E(:);

Pe = real(E.*conj(I));                          % SG: power at the internal EMF
term = (types ~= 1);                            % converter-based sources
Pe(term) = real(Vb(term).*conj(I(term)));       % converters: power at the terminal
Qe = imag(Vb.*conj(I));
Im = abs(I)./ratio;
end

function n = mixed_make_network(p, types)
% Network data for the mixed cases. A GFL has no source admittance.
assert(any(types == 1 | types == 3), ...
    'At least one grid-forming SG or GFM is needed.');
n.types = types;
n.P0 = real(p.Sgen);
n.Q0 = imag(p.Sgen);
n.Ynn = p.Ybus;
n.Yg = zeros(p.ng,1);  n.Emag = zeros(p.ng,1);
n.delta0 = NaN(p.ng,1);  n.Zsrc = zeros(p.ng,1);

for i = 1:p.ng
    b  = p.genbus(i);
    I0 = conj(p.Sgen(i)/p.Vpf(b));
    if types(i) == 4, continue; end              % GFL: current source only

    % Coupling impedance of the forming source (system pu).
    if types(i) == 1
        Xdev = p.sgXdp;
    elseif types(i) == 3
        Xdev = p.gfmXc;
    else
        error('Device code must be SG=1/GFM=3/GFL=4.');
    end
    Xsys = Xdev*p.Sbase/p.rating(i);
    Rsys = 0;
    if types(i) == 3, Rsys = p.rg.Rc*p.Sbase/p.rating(i); end
    Zs = Rsys + 1i*Xsys;
    n.Zsrc(i) = Zs;
    n.Yg(i)   = 1/Zs;

    % Internal EMF and angle from the power-flow solution.
    E = p.Vpf(b) + Zs*I0;
    n.Emag(i)   = abs(E);
    n.delta0(i) = angle(E);
    n.Ynn(b,b)  = n.Ynn(b,b) + n.Yg(i);
end

n.Z = n.Ynn\eye(9);
n.loadIdx = find(abs(p.Sload) > 1e-13);
n.Zll  = n.Z(n.loadIdx, n.loadIdx);
n.Zcol = n.Z(:, n.loadIdx);
end

function [x0, pos] = mixed_initial_state(n, p, types)
% Pack the device states into one vector, using pos(i) as each state offset.
% SG: 6 states; GFM: 4 states; GFL: 9 states.
pos = zeros(p.ng,1);
x0  = [];
for i = 1:p.ng
    pos(i) = numel(x0) + 1;
    if types(i) == 1
        x0=[x0;SG.sg_initial_state(n,p,i)]; %#ok<AGROW>
    elseif types(i)==3
        x0=[x0;GFM.gfm_initial_state(n,p,i)]; %#ok<AGROW>
    else
        % GFL: steady state at its bus voltage and current.
        b  = p.genbus(i);
        I0 = conj(p.Sgen(i)/p.Vpf(b));
        x0 = [x0; GFL.gfl_initialize(p.Vpf(b), I0, GFL.gfl_unit(p,i))];          %#ok<AGROW>
    end
end
end

function E = mixed_source_emf(x, i, n, p, pos)
% Internal EMF phasor of source i in the mixed network (cases E-G).
% The GFM magnitude follows the Q-V droop, the SG magnitude is constant.
j  = pos(i);
Em = n.Emag(i);
if n.types(i) == 3
    r  = p.rating(i)/p.Sbase;
    Em = GFM.rgfm_em(x(j+3), n.Emag(i), n.Q0(i)/r, p.rg);
end
E = Em*exp(1i*x(j));
end

function [Pe, V, ok, residual, Qe, Im, limDiag] = mixed_electrical_power(x, post, n, p, pos)
% Algebraic network solution at one instant, with constant-power loads, a
% Norton GFL and Thevenin SG and GFM sources. Full Newton steps are tried
% from several fixed starting points, and only a converged high-voltage
% solution is accepted. If a GFM current exceeds Ith, the current limiter
% (virtual impedance and saturation) is applied through gfm_limited_solve.
limDiag=[];
B = zeros(9,1);  Bgfl = zeros(9,1);              % bus current injections
E = zeros(p.ng,1);  Ivec = zeros(p.ng,1);

% --- source EMFs and Norton current injections ---------------------------
for i = 1:p.ng
    b = p.genbus(i);  j = pos(i);
    if n.types(i) == 4
        Ivec(i) = GFL.gfl_current_injection(x(j:j+8), GFL.gfl_unit(p,i));   % GFL: current source
        B(b)    = B(b)    + Ivec(i);
        Bgfl(b) = Bgfl(b) + Ivec(i);
    else
        E(i) = mixed_source_emf(x, i, n, p, pos);           % SG/GFM: EMF
        B(b) = B(b) + n.Yg(i)*E(i);
    end
end
Vopen = n.Z*B;                                    % bus voltages with no load

% --- load buses ----------------------------------------------------------
S = p.Sload;
if post, S(p.stepIdx) = S(p.stepIdx) + p.Sincrement; end
linear = isfield(n,'linear') && n.linear;
if isfield(n,'pqFraction') && n.pqFraction>0 && n.pqFraction<1
    % Only the PQ fraction enters Newton and the VI/CSA limiter solve.
    S = n.pqFraction*S;
end
if linear
    % Fault study: the loads are constant impedances that are
    % already part of n.Ynn, so the network is linear and needs no Newton
    % iteration. This also works at the very low voltages of a fault.
    V = Vopen;  ok = true;  residual = 0;  S = zeros(9,1);
else
    % Newton solution of the constant-power loads from several starting points.
    Sl = S(n.loadIdx);  nv = numel(n.loadIdx);
    vpf   = p.Vpf(n.loadIdx);
    vopen = Vopen(n.loadIdx);
    vang  = exp(1i*angle(vopen));
    seeds = [vpf, vopen, vang, .9*vang, 1.1*vang, 1.2*vpf, .8*vpf, ...
             vpf + .5*(vopen - vpf), vpf + .2*(vopen - vpf), vpf - .2*(vopen - vpf), ...
             vpf + .3i*ones(nv,1), vpf - .3i*ones(nv,1), ...
             vopen + .2i*ones(nv,1), vopen - .2i*ones(nv,1)];

    ok = false;  residual = Inf;  VL = NaN(nv,1);
    for guess = 1:size(seeds,2)
        [vtest, converged, rtest] = GFM.mixed_newton_full_step( ...
            seeds(:,guess), vopen, Sl, n.Zll, p.loadTol, 40);
        if converged && min(abs(vtest)) > p.mixedVoltageRootFloor
            VL = vtest;  residual = rtest;  ok = true;
            break
        end
    end
    if ~ok
        Pe = NaN(p.ng,1);  V = NaN(9,1);  Qe = Pe;  Im = Pe;
        return
    end
    V = Vopen - n.Zcol*conj(Sl./VL);
end

% --- source currents and powers ------------------------------------------
for i = 1:p.ng
    if n.types(i) ~= 4
        Ivec(i) = n.Yg(i)*(E(i) - V(p.genbus(i)));
    end
end
[Pe, Qe, Im] = source_pq(V, Ivec, E, n.types, p);
if nargout>=7
    limDiag=struct('ZviDevice',zeros(p.ng,1),'CSA',false(p.ng,1),'UnrestrictedCurrent',Im);
end

% --- GFM current limiter if a GFM current exceeds Ith --------------------
if any(n.types(:) == 3 & Im > p.rg.Ith)
    net = struct('Ynn',n.Ynn, 'Yg',n.Yg, 'Zsrc',n.Zsrc, ...
                 'types',n.types, 'loadIdx',n.loadIdx, 'linear',linear);
    if nargout>=7
        [V2,I2,~,ok2,res2,ld]=GFM.gfm_limited_solve(net,E,Bgfl,S,Im,V,p);
        limDiag.ZviDevice=ld.ZviDevice; limDiag.CSA=ld.CSA;
    else
        [V2, I2, ~, ok2, res2] = GFM.gfm_limited_solve(net, E, Bgfl, S, Im, V, p);
    end
    if ~ok2
        ok = false;  Pe = NaN(p.ng,1);  V = NaN(9,1);  Qe = Pe;  Im = Pe;
        return
    end
    V = V2;  residual = res2;
    I2(n.types == 4) = Ivec(n.types == 4);       % keep the GFL current
    [Pe, Qe, Im] = source_pq(V, I2, E, n.types, p);
end
end

function dx = mixed_rhs(t, x, post, n, p, types, pos)
% Right-hand side of the mixed network: SG with GAST, GFM virtual machine
% and GFL control dynamics.
GFM.limiter_stats('rhs');
if fault_clock('check')                           % hard wall-clock cap, also inside a stalled step
    error('FAULT_TIME_LIMIT: simulation exceeded the wall-clock limit.');
end
[Pe, V, ok, ~, Qe, Im] = mixed_electrical_power(x, post, n, p, pos);
if ~ok
    error(['Mixed-network high-voltage root unavailable at t=%.5f s; ' ...
           'check model limits and physical loadability.'], t);
end
dx = zeros(size(x));

for i = 1:p.ng
    j = pos(i);
    ratio = p.rating(i)/p.Sbase;

    if types(i) == 1
        % SG owns its six-state swing/governor equations.
        dx(j:j+5)=SG.sg_network_rhs(t,x(j:j+5),p,i,n.P0(i),Pe(i));
    elseif types(i)==3
        % GFM owns its four-state VSM and power-filter equations.
        dx(j:j+3)=GFM.gfm_network_rhs(x(j:j+3),p,i,n.P0(i),Pe(i),Qe(i),Im(i));
    else
        % GFL: PLL, P-Q controller and current limiter, driven by its bus voltage
        b = p.genbus(i);
        dx(j:j+8) = GFL.gfl_dynamic_rhs(t, x(j:j+8), V(b), ...
                        n.P0(i)/ratio, n.Q0(i)/ratio, GFL.gfl_unit(p,i));
    end
end
end

function nets = fault_networks(n0, p)
% Network matrices of the three stages (plus a check network).
nets.pre  = n0;
nets.flt  = fault_stage_network(n0, p, 'fault');
nets.post = fault_stage_network(n0, p, 'post');
nets.chk  = fault_stage_network(n0, p, 'check');   % intact, Z-loads, no fault
end

function n = fault_stage_network(n0, p, stage)
% Copy of the mixed network n0 with the admittance matrix of one stage.
n = n0;
switch stage
    case 'fault'
        Y = p.Ybus;      zFrac = 1;  addFault = true;
    case 'post'
        Y = p.YbusPost;  zFrac = post_z_fraction(p);  addFault = false;
    case 'check'
        Y = p.Ybus;      zFrac = 1;  addFault = false;
    otherwise
        error('Unknown fault stage "%s".', stage);
end

% Source admittances of the SG and GFM (zero for a GFL).
for i = 1:p.ng
    b = p.genbus(i);
    Y(b,b) = Y(b,b) + n0.Yg(i);
end

% Constant-impedance loads from the power-flow voltages.
if zFrac==1
    Y = Y + diag(conj(p.Sload)./abs(p.Vpf).^2); % unchanged baseline
elseif zFrac>0
    Y = Y + zFrac*diag(conj(p.Sload)./abs(p.Vpf).^2);
end

% Fault impedance at the faulted bus.
if addFault
    fb = p.fault.bus;
    Y(fb,fb) = Y(fb,fb) + 1/p.fault.Zf;
end

n.Ynn  = Y;
n.Z    = Y\eye(p.nb);
n.Zll  = n.Z(n.loadIdx, n.loadIdx);
n.Zcol = n.Z(:, n.loadIdx);
n.linear = (zFrac==1);                           % read by mixed_electrical_power
n.pqFraction = 1-zFrac;
end

function [pre, nets, pos] = fault_setup(p, types)
% Network, initial state and pre-fault run of one source mix.
n0 = mixed_make_network(p, types);
[x0, pos] = mixed_initial_state(n0, p, types);
nets = fault_networks(n0, p);
pre  = fault_prefault(nets, p, x0, types, pos);
end

function ts = fault_span(a, b, dt)
% Output times from a to b in steps of dt; b is always the last point.
ts = (a:dt:b)';
if isempty(ts) || abs(ts(end) - b) > 1e-10
    ts = [ts; b];
end
end

function pre = fault_prefault(nets, p, x0, types, pos)
% Prefault simulation from t = 0 to the fault inception. It is computed once
% per case and reused by every clearing time of the CCT search.
tf = p.fault.tStart;
assert(p.GTreleasetime < tf, 'Fault must start after the governor release.');
fault_clock('set', Inf);                          % no wall-clock limit for the prefault run
[ta, xa] = ode15s(@(tt,xx) mixed_rhs(tt,xx,false,nets.pre,p,types,pos), ...
                  fault_span(0, p.GTreleasetime, p.dt), x0, p.options);
[tb, xb] = ode15s(@(tt,xx) mixed_rhs(tt,xx,false,nets.pre,p,types,pos), ...
                  fault_span(p.GTreleasetime, tf, p.dt), xa(end,:)', p.options);
assert(abs(ta(end)-p.GTreleasetime)<1e-6 && abs(tb(end)-tf)<1e-6, ...
    'Prefault integration did not reach the requested time.');
pre.t = [ta; tb(2:end)];
pre.x = [xa; xb(2:end,:)];
end

function [t, x, res] = fault_run(pre, nets, p, types, pos, tClear, tEnd, stopOnAngle)
% Fault and post-fault simulation for one clearing time tClear.
% stopOnAngle defaults to true. The separate GFL PLL test sets it false so
% PLL recovery can be assessed independently of the SG/GFM rotor-angle event.
if nargin < 8 || isempty(stopOnAngle), stopOnAngle = true; end
% Every run starts its own wall-clock window (p.fault.trialTimeLimit, Inf = none).
% mixed_rhs enforces it, so a stale clock from an earlier trial cannot abort this run.
fault_clock('set', p.fault.trialTimeLimit);
% Returns the full time series (prefault included) and res with
%   stable     true only if the run reached tEnd and the angle limit was not reached
%   failed     true if the solver stopped early or raised an error (numerical
%              failure, NOT a physical instability)
%   maxSep_deg largest angle difference between grid-forming sources (deg)
%   tEvent     time at which the angle limit was reached (NaN if never)
%   msg        text describing a solver failure
%   A one-sample post-clearing segment is handled without invalid indexing.
tf = p.fault.tStart;  tc = tf + tClear;
t = pre.t;  x = pre.x;
res = struct('stable',true, 'failed',false, 'maxSep_deg',NaN, 'tEvent',NaN, 'msg','', ...
             'turned',false, 'firstPeakDeg',NaN, 'tPeak',NaN, 'noPeak',false, 'endRise',NaN);
try
    xs = pre.x(end,:)';

    % Rotor-angle event termination is used for the SG/GFM CCT. The GFL-only
    % PLL test deliberately disables this event and applies its own criterion.
    opt = p.fault.options;
    if stopOnAngle
        opt = odeset(opt, 'Events', ...
                     @(tt,xx) fault_angle_event(xx, p, types, pos));
    elseif isfield(p.fault,'gflAbortSepDeg') && isfinite(p.fault.gflAbortSepDeg)
        % PLL-only runs: no 180-degree stop, but a runaway trajectory (separation
        % beyond gflAbortSepDeg) is stopped so it cannot stall the solver.
        pE = p;  pE.fault.angleLimitDeg = p.fault.gflAbortSepDeg;
        opt = odeset(opt, 'Events', ...
                     @(tt,xx) fault_angle_event(xx, pE, types, pos));
    end
    if isfinite(p.fault.trialTimeLimit)
        opt = odeset(opt, 'OutputFcn', @fault_outfcn);   % stops a run that exceeds the time limit
    end

    % Fault on (skipped for tClear = 0).
    if tClear > 1e-9
        [tb, xb, teF, odeInfo] = fault_ode(@(tt,xx) mixed_rhs(tt,xx,false,nets.flt,p,types,pos), ...
                               fault_span(tf, tc, p.dt), xs, opt);
        t = [t; tb(2:end)];  x = [x; xb(2:end,:)];  xs = xb(end,:)';
        if ~isempty(teF)                          % limit reached during the fault
            res.tEvent = teF(1);  res.stable = false;
        elseif tb(end) < tc - 1e-6                % ode15s gave up early
            res.stable = false;  res.failed = true;
            res.msg = sprintf('During fault at t=%.6f s: %s',tb(end),odeInfo);
        end
    end

    % Fault cleared, line 8-9 out.
    % With the rotor event disabled (PLL-only runs) the post-fault segment is always
    % integrated unless the fault segment itself failed.
    if ~res.failed && ~isfinite(res.tEvent)
        [tp, xp, te, odeInfo] = fault_ode(@(tt,xx) mixed_rhs(tt,xx,false,nets.post,p,types,pos), ...
                              fault_span(tc, tEnd, p.dt), xs, opt);
        t = [t; tp(2:end)];  x = [x; xp(2:end,:)];
        if ~isempty(te)
            res.tEvent = te(1);  res.stable = false;
        elseif tp(end) < tEnd - 1e-6              % ode15s gave up early
            res.stable = false;  res.failed = true;
            res.msg = sprintf('After clearing at t=%.6f s: %s',tp(end),odeInfo);
        end
    end
catch ME
    res.stable = false;  res.failed = true;  res.msg = ME.message;
end

% Largest angle difference between the grid-forming sources after the fault.
pF  = pos(types(:) ~= 4);
sep = (max(x(:,pF),[],2) - min(x(:,pF),[],2))*180/pi;
res.maxSep_deg = max(sep(t >= tf - 1e-9));
if res.maxSep_deg >= p.fault.angleLimitDeg, res.stable = false; end

% A solver stop at a large angle separation is an angle runaway (unstable), not a
% numerical failure. A stop caused by the wall-clock limit is never reclassified.
% Not applied to PLL-only runs (stopOnAngle = false), which keep their own handling.
if stopOnAngle && res.failed && ~fault_clock('check') && ...
        res.maxSep_deg >= p.fault.runawayDeg
    res.failed = false;  res.stable = false;  res.tEvent = t(end);
    res.msg = [res.msg ' [treated as angle runaway]'];
end

% First-swing analysis: after clearing, find the first peak of the separation,
% i.e. the first time it falls turnbackDeg below its running maximum.
jc = (t >= tc - 1e-9);
if any(jc) && ~res.failed
    tt = t(jc);  sc = sep(jc);
    rmax = cummax(sc);

    % A rotor-angle event can terminate integration exactly at clearing. In
    % that case there may be only one sample in sc. Never form sc(0): retain
    % the event as unstable and mark the first-swing settling metric unknown.
    if numel(sc) >= 2
        nb = min(numel(sc)-1, max(1, round(0.5/p.dt)));
        res.endRise = sc(end) - sc(end-nb);  % rise over up to the last 0.5 s (deg)
    else
        res.endRise = NaN;
    end

    k1 = find(rmax - sc >= p.fault.turnbackDeg, 1);
    if ~isempty(k1)
        res.turned = true;
        [res.firstPeakDeg, ip] = max(sc(1:k1));
        res.tPeak = tt(ip);
    else
        res.firstPeakDeg = max(sc);
        % One sample is insufficient to demonstrate settling. A finite event
        % time remains an instability; otherwise the trial is conservatively
        % treated as having no resolved first-swing peak.
        res.noPeak = isnan(res.tEvent) && ...
            (numel(sc) < 2 || res.endRise > p.fault.settleDeg);
    end
end
end

function out = fault_clock(cmd, lim)
% Wall-clock limit for one simulation. 'set' starts the clock, 'check' tells
% whether the limit has been exceeded.
persistent t0 limit
out = false;
if strcmp(cmd, 'set')
    t0 = tic;  limit = lim;
elseif strcmp(cmd, 'check')
    out = ~isempty(t0) && toc(t0) > limit;
end
end

function status = fault_outfcn(~, ~, flag)
% ODE output function: returning true stops the solver (time limit reached).
status = false;
if isempty(flag), status = fault_clock('check'); end
end

function [val, term, dirn] = fault_angle_event(x, p, types, pos)
% ODE event: crossing of the rotor-angle separation limit.
d = x(pos(types(:) ~= 4));                        % SG and GFM internal angles
val  = p.fault.angleLimitDeg*pi/180 - (max(d) - min(d));
term = 1;                                         % stop the integration
dirn = -1;                                        % only when val decreases
end

function [t, x, te, info] = fault_ode(rhs, span, x0, opt)
% Keep the farthest valid partial trajectory and report each failed attempt
% in ONE compact line. Only known integration-tolerance warnings are
% suppressed; other MATLAB warnings remain visible. Restore warning state.
wstate = warning;
cleanup = onCleanup(@() warning(wstate)); %#ok<NASGU>
warning('off','MATLAB:ode15s:IntegrationTolNotMet');
warning('off','MATLAB:ode23t:IntegrationTolNotMet');
warning('off','MATLAB:ode23tb:IntegrationTolNotMet');
warning('off','backtrace');
% Verification must NOT silently fall back to looser error tolerances.
% All alternatives inherit RelTol and AbsTol, reducing only MaxStep.
small = odeset(opt, 'MaxStep',min(odeget(opt,'MaxStep',.002),.001));
tries = {@ode15s,opt; @ode15s,small; @ode23t,small; @ode23tb,small};
notes = cell(0,1); t=span(1); x=x0(:)'; te=[]; info='';
hasEvent = ~isempty(odeget(opt,'Events'));
for a=1:size(tries,1)
    if fault_clock('check')
        notes{end+1,1}='wall-clock limit reached'; %#ok<AGROW>
        break
    end
    solverName=func2str(tries{a,1});
    try
        [ta,xa,tea] = tries{a,1}(rhs,span,x0,tries{a,2});
        if isempty(ta) || ~isreal(xa) || any(~isfinite(xa(:))) || any(~isfinite(ta))
            notes{end+1,1}=sprintf('%s #%d invalid trajectory',solverName,a); %#ok<AGROW>
            continue
        end
        if ta(end)>t(end), t=ta; x=xa; end
        if (hasEvent && ~isempty(tea)) || ta(end)>=span(end)-1e-6
            t=ta; x=xa; te=tea;
            if a>1
                fprintf('    ODE fallback recovered: %s #%d, t=%.6f s\n',solverName,a,t(end));
            end
            return
        end
        notes{end+1,1}=sprintf('%s #%d stopped at %.6f s',solverName,a,ta(end)); %#ok<AGROW>
    catch ME
        notes{end+1,1}=sprintf('%s #%d [%s]: %s',solverName,a,ME.identifier,ME.message); %#ok<AGROW>
    end
end
if fault_clock('check'), notes{end+1,1}='wall-clock limit reached'; end
info=strjoin(notes,' | ');
if isempty(info), info='No solver completed the segment'; end
fprintf('    ODE INDETERMINATE [%.6f to %.6f s]: %s\n',span(1),span(end),info);
end

function [t, f, x] = run_isolated_gast(p, isGFM, H, stepDevicePU)
% Single device on an ideal bus: an SG with GAST, or the GFM.
% Table II test: a 10 MW step on a 200 MVA device, i.e. 0.05 device pu.
% The run is split at the governor release and at the load step, so the
% solver never integrates across a discontinuity.
assert(abs(stepDevicePU - p.isolatedStepDevicePU) < 1e-12, ...
    'Isolated simulation must use the configured 10 MW device-pu disturbance.');
step = stepDevicePU;
pref = p.isolatedPreloadDevicePU;

if isGFM
    % GFM state z = [dw_pu; Pf]; Pe = preload + step on an ideal bus.
    x0   = [0; pref];
    rhs  = @(tt,z,post) GFM.gfm_isolated_rhs(z, post, step, pref, p);
    freq = @(xx) p.f0*(1 + xx(:,1));
else
    % SG state z = [omega_pu; x1; x2; xTemp; xTurbine].
    assert(H > 0, 'An SG requires H>0.');
    x0   = [1; pref; pref; pref; pref];
    rhs  = @(tt,z,post) SG.isolated_sg_rhs(tt, z, post, H, step, p, pref);
    freq = @(xx) p.f0*xx(:,1);
end

% Both discontinuities, in chronological order.
breaks = unique([0; p.eventSingle; p.GTreleasetime; p.endSingle]);
assert(breaks(1) == 0 && breaks(end) == p.endSingle);

t = [];  x = [];  state = x0;
for b = 1:(numel(breaks)-1)
    aa = breaks(b);  bb = breaks(b+1);
    tspan = (aa:p.dt:bb)';
    if abs(tspan(end) - bb) > 1e-10, tspan = [tspan; bb]; end
    isPost = (aa >= p.eventSingle - 1e-12);      % segment after the step?
    [ts, xs] = ode15s(@(tt,z) rhs(tt,z,isPost), tspan, state, p.options);
    if b > 1, ts = ts(2:end); xs = xs(2:end,:); end   % drop the repeated first point
    t = [t; ts];  x = [x; xs];                   %#ok<AGROW>
    state = x(end,:)';
end
f = freq(x);
assert(all(isfinite(f)), 'Nonfinite isolated frequency.');
end

function [t,f,uf]=baseline_network_step(q,types)
% Same mixed network and GFM limiter as the fault study; intact PQ loads.
% Existing study mapping: MATPOWER bus 5, 31.5 MW + 11.5 Mvar.
net=mixed_make_network(q,types); [x0,pos]=mixed_initial_state(net,q,types);
pre=fault_prefault(fault_networks(net,q),q,x0,types,pos);
fault_clock('set',q.fault.trialTimeLimit);
[t2,x2]=ode15s(@(tt,xx) mixed_rhs(tt,xx,true,net,q,types,pos),fault_span(q.eventNet,q.eventNet+20,q.dt),pre.x(end,:)',q.options);
assert(t2(end)>=q.eventNet+20-1e-8,'Incomplete load-step trajectory');
t=[pre.t;t2(2:end)]; x=[pre.x;x2(2:end,:)]; uf=zeros(numel(t),numel(types));
for i=1:numel(types), if types(i)==1, uf(:,i)=q.f0*x(:,pos(i)+1)/q.ws; else, uf(:,i)=q.f0*(1+x(:,pos(i)+1)); end, end
f=uf*q.rating(:)/sum(q.rating); fault_clock('set',Inf);
end

function [hz,gr,r2]=baseline_average_mode(t,f)
% Descriptive peak-envelope fit, NOT the paper's matrix-pencil damping ratio.
% Return NaN if no credible oscillatory envelope is identifiable.
hz=NaN; gr=NaN; r2=NaN; fin=mean(f(t>=t(end)-1)); a=abs(f-fin);
ii=find(t(2:end-1)>=.5 & t(2:end-1)<=10 & a(2:end-1)>a(1:end-2) & a(2:end-1)>=a(3:end) & a(2:end-1)>1e-4)+1;
if numel(ii)<4, return; end
% absolute peaks are nominally half-periods; reject inconsistent spacings.
periods=diff(t(ii)); med=median(periods); if med<=0 || any(abs(periods-med)>.3*med), return; end
z=log(a(ii)); c=polyfit(t(ii),z,1); rr=1-sum((z-polyval(c,t(ii))).^2)/max(eps,sum((z-mean(z)).^2));
if rr<.9, return; end
hz=1/(2*med); gr=c(1); r2=rr;
end

function m = metrics(t, f, te, win)
% Frequency metrics after an event at time te.
%   rocof : largest |slope| of f over a sliding window of length win (Hz/s)
%   nadir : lowest frequency after the event (Hz)
%   final : mean frequency over the last second (Hz)
t = t(:);  f = f(:);
dt = median(diff(t));
nw = round(win/dt);                              % window length in samples
assert(abs(nw*dt - win) < 1e-7, 'Sampling window not an integer multiple of dt.');
j = find(t >= te - 1e-9, 1, 'first');
slope = (f(j+nw:end) - f(j:end-nw))/win;
m.rocof = max(abs(slope));
m.nadir = min(f(j:end));
m.final = mean(f(t > t(end) - 1));
end

% =========================================================================
% 3. Equilibrium and local modal analysis
% =========================================================================

function y=modal_reduce(x,pos,ref,keep)
% Modal reduce.
x=x(:); x(pos)=x(pos)-x(ref); x(pos)=atan2(sin(x(pos)),cos(x(pos))); y=x(keep);
end

function x=modal_lift(y,ref,keep)
% Modal lift.
x=zeros(numel(y)+1,1); x(keep)=y; x(ref)=0;
end

function [dy,om,dx]=modal_rhs(y,net,p,types,pos,ref,keep)
% Modal rhs.
x=modal_lift(y,ref,keep); dx=mixed_rhs(p.fault.tStart,x,false,net,p,types,pos);
om=dx(ref); dx(pos)=dx(pos)-om; dy=dx(keep);
end

function [best,err,it,seed,nroots]=modal_equilibrium(fun,seeds,names,scale,m,net,p,types,pos,ref,keep)
% Search for eligible reduced-frame equilibria from candidate initial states.
best=seeds(:,1); err=Inf; it=0; seed='NONE'; roots=[];
for k=1:size(seeds,2)
    z=seeds(:,k)./scale; ff=@(u) fun(u.*scale)./scale;
    try
        for j=1:m.eqMaxIter
            f=ff(z); e=norm(f,inf); if e<=m.eqTol, break; end
            A=modal_fd(ff,z,1e-5); % in scaled coordinates
            if rcond(A)>1e-12, d=-A\f; else, d=-lsqminnorm(A,f); end
            if norm(d,inf)>2, d=d*(2/norm(d,inf)); end
            improved=false;
            for step=2.^(0:-1:-16)
                z1=z+step*d;
                try, f1=ff(z1); catch, continue; end
                if norm(f1,2)<norm(f,2), z=z1; improved=true; break; end
            end
            if ~improved
                % Damped least squares fallback, no model modification.
                for mu=[1e-6 1e-4 1e-2 1]
                    d=-(A'*A+mu*eye(size(A)))\(A'*f);
                    for step=2.^(0:-1:-10)
                        z1=z+step*d;
                        try, f1=ff(z1); catch, continue; end
                        if norm(f1,2)<norm(f,2), z=z1; improved=true; break; end
                    end
                    if improved, break; end
                end
            end
            if ~improved, break; end
        end
        y=z.*scale; x=modal_lift(y,ref,keep); y=modal_reduce(x,pos,ref,keep); e=norm(ff(y./scale),inf);
        if e>m.eqTol || ~modal_eligible(y,net,p,types,pos,ref,keep), continue; end
        if isempty(roots) || all(vecnorm((roots-y)./scale,inf,1)>1e-4), roots=[roots y]; end %#ok<AGROW>
        % Prefer the first eligible root (prefault continuation seed); count distinct roots.
        if ~isfinite(err), best=y; err=e; it=j; seed=names{k}; end
    catch ME, fprintf('  Equilibrium seed %s: %s\n',names{k},ME.message); end
end
nroots=size(roots,2);
end

function ok=modal_eligible(y,net,p,types,pos,ref,keep)
% Modal eligible.
x=modal_lift(y,ref,keep); [~,V,ok]=mixed_electrical_power(x,false,net,p,pos);
if ~ok, return; end
pa=x(pos(types~=4)); ok=all(isfinite(V)) && min(abs(V(p.genbus)))>.6 && max(pa)-min(pa)<pi;
for i=find(types(:)==4)', ok=ok && cos(x(pos(i))-angle(V(p.genbus(i))))>0; end
end

function A=modal_fd(fun,z,h)
% Modal fd.
n=numel(z); A=zeros(n); for j=1:n, d=zeros(n,1); d(j)=h; A(:,j)=(fun(z+d)-fun(z-d))/(2*h); end
end

function [J,direction,crossed]=modal_jacobians(fun,y,scale,m,net,p,types,pos,ref,keep)
% Compare multiple perturbation sizes and active-set consistency.
z=y./scale; f=@(u) fun(u.*scale)./scale; n=numel(y); J=zeros(n,n,numel(m.fdSteps)); f0=f(z); direction=0; crossed=false;
sig0=modal_signature(y,net,p,types,pos,ref,keep);
for k=1:numel(m.fdSteps)
    h=m.fdSteps(k); for j=1:n
        d=zeros(n,1); d(j)=h; a=(f(z+d)-f0)/h; b=(f0-f(z-d))/h; J(:,j,k)=(a+b)/2;
        if k==numel(m.fdSteps)
            direction=max(direction,norm(a-b,2)/max([1 norm(a,2) norm(b,2)]));
            crossed=crossed || ~isequal(sig0,modal_signature((z+d).*scale,net,p,types,pos,ref,keep)) || ~isequal(sig0,modal_signature((z-d).*scale,net,p,types,pos,ref,keep));
        end
    end
end
end

function r=modal_col_error(A,B)
% Modal col error.
r=max(vecnorm(A-B,2,1)./max(1,max(vecnorm(A,2,1),vecnorm(B,2,1))));
end

function sig=modal_signature(y,net,p,types,pos,ref,keep)
% Identify limiter active-set changes during finite differences.
x=modal_lift(y,ref,keep); [~,V,ok,~,~,I,ld]=mixed_electrical_power(x,false,net,p,pos); assert(ok,'Network failed during active-set audit'); sig=[];
for i=1:p.ng
    j=pos(i); ratio=p.rating(i)/p.Sbase; v=abs(V(p.genbus(i)));
    if types(i)==1
        dr=net.P0(i)/ratio-(x(j+1)/p.ws-1)/p.Rsg; tg=p.GLoadMax+p.GKtemp*(p.GLoadMax-x(j+4));
        a=[dr<=tg x(j+2)<=p.GVmin x(j+2)>=p.GVmax];
    elseif types(i)==3
        em=net.Emag(i)-p.rg.nq*(x(j+3)-net.Q0(i)/ratio);
        a=[I(i)>p.rg.Ith abs(ld.ZviDevice(i))>1e-10 ld.CSA(i) em<=p.rg.Emin em>=p.rg.Emax];
    else
        g=GFL.gfl_unit(p,i); w=g.wb+g.KpPLL*x(j+1)+g.KiPLL*x(j+2);
        [~,raw,lim]=GFL.gfl_current_reference(x(j:j+8),v,net.P0(i)/ratio,net.Q0(i)/ratio,g);
        a=[w<=g.wMin w>=g.wMax lim abs(raw)>g.Imax v<=g.vPLLFreezeLo v>=g.vPLLFreezeHi v<g.vSupportStart v<=g.vQHoldLo v>=g.vQHoldHi v<=g.vReactivePriority v>=g.vReactivePriority+g.vReactiveBand];
    end
    sig=[sig logical(a)]; %#ok<AGROW>
end
end

function match=modal_match(a,b)
% Greedy one-to-one closest matching; report individual drift, especially near axis.
match=NaN(size(a)); D=abs(a(:)-b(:).');
for k=1:numel(a), [~,ix]=min(D(:)); [i,j]=ind2sub(size(D),ix); match(i)=b(j); D(i,:)=Inf; D(:,j)=Inf; end
end

function [labels,unit,kind]=modal_labels(p,types,pos,keep)
% Modal labels.
n=max(keep); labels=cell(n,1); kind=cell(n,1); unit=zeros(n,1);
for i=1:p.ng
    k=modal_type(types(i)); if types(i)==1, names={'delta','omega','GAST_x1','GAST_x2','GAST_temp','GAST_Tm'}; if isfield(p,'sgReferenceGAST') && p.sgReferenceGAST, names={'delta','omega','GAST_valve','GAST_power','GAST_temp','AUX_padding'}; end; elseif types(i)==3, names={'delta','dw','Pf','Qf'}; else, names={'PLL_theta','PLL_filter','PLL_integrator','Pf','Qf','P_integrator','Q_integrator','I_reactive','I_active'}; end
    for j=1:numel(names), ix=pos(i)+j-1; labels{ix}=sprintf('%s B%d %s',k,p.genbus(i),names{j}); kind{ix}=k; unit(ix)=i; end
end
labels=labels(keep); unit=unit(keep); kind=kind(keep);
end

function k=modal_type(t)
% Modal type.
if t==1, k='SG'; elseif t==3, k='GFM'; else, k='GFL'; end
end

function [sig,fr,r2]=modal_fit(t,c)
% Modal fit.
t=t(:); c=c(:); a=log(max(abs(c),realmin)); M=[ones(size(t)) t-t(1)]; b=M\a; sig=b(2); ph=unwrap(angle(c)); z=M\ph; fr=abs(z(2))/(2*pi); r2=1-sum((a-M*b).^2)/max(sum((a-mean(a)).^2),eps);
end

function a=sg_audit_point(q,types,stage,m,previous)
% Find rotating equilibrium, finite-difference Jacobian and eigenvalue reliability.
fault_clock('set',Inf); n0=mixed_make_network(q,types); [x0,pos]=mixed_initial_state(n0,q,types); nets=fault_networks(n0,q);
switch stage
    case 'PRE_PQ', net=nets.pre;
    case {'POST_Z','POST_PQ','POST_MIXED'}
        assert(strcmp(stage,load_stage_name(q)),'Modal stage/load-model mismatch.');
        net=nets.post;
    case 'INTACT_Z', net=nets.chk;
    otherwise, error('Unknown audit stage');
end
ref=pos(find(types~=4,1)); keep=setdiff((1:numel(x0))',ref,'stable');
y0=modal_reduce(x0,pos,ref,keep); scale=max(abs(y0),.1); scale(ismember(keep,pos))=1;
for i=find(types(:)==1)', scale(keep==pos(i)+1)=1; end
for i=find(types(:)==3)', scale(keep==pos(i)+1)=.01; end
fun=@(y) modal_rhs(y,net,q,types,pos,ref,keep);
seeds=y0; names={'INITIAL'}; if ~isempty(previous), seeds=[previous y0]; names={'CONTINUATION','INITIAL'}; end
[y,err,~,~,nr]=modal_equilibrium(fun,seeds,names,scale,m,net,q,types,pos,ref,keep);
assert(err<=m.eqTol,'No eligible equilibrium (residual %.3g)',err);
[Jset,dir,crossed]=modal_jacobians(fun,y,scale,m,net,q,types,pos,ref,keep);
J=Jset(:,:,2); je=modal_col_error(J,Jset(:,:,3)); [VR,LL]=eig(J); lam=diag(LL); [~,ix]=sort(real(lam),'descend'); lam=lam(ix); VR=VR(:,ix); W=VR\eye(size(VR));
drift=abs(modal_match(lam,eig(Jset(:,:,3)))-lam); coarse=abs(modal_match(lam,eig(Jset(:,:,1)))-lam);
er=norm(J*VR-VR*diag(lam),'fro')/max(1,norm(J,'fro')*norm(VR,'fro'));
cv=cond(VR); reliable=je<=m.jacTol && dir<=m.directionTol && ~crossed && all(drift<=m.eigAbsTol+m.eigRelTol*abs(lam)) && all(coarse<=m.eigAbsTol+m.eigRelTol*abs(lam)) && er<=m.eigResidualTol && cv<=m.eigCondMax && nr==1;
alpha=max(real(lam)); k=find(imag(lam)>1e-6,1); if isempty(k), k=1; end
status=sg_audit_status(alpha,reliable,max(drift),m);
[~,om]=modal_rhs(y,net,q,types,pos,ref,keep); [labels,unit]=modal_labels(q,types,pos,keep);
a=struct('y',y,'scale',scale,'J',J,'lam',lam,'VR',VR,'W',W,'k',k,'osc',lam(k),'alpha',alpha,'status',status,'reliable',reliable,'eqerr',err,'hz',q.f0+om/(2*pi),'jerr',je,'dir',dir,'drift',max(drift),'crossed',crossed,'condV',cv,'roots',nr,'net',net,'pos',pos,'ref',ref,'keep',keep,'fun',fun,'labels',{labels},'unit',unit);
end

function status=sg_audit_status(alpha,reliable,drift,m)
% Sg audit status.
if ~reliable, status='LINEARIZATION_CAUTION'; elseif alpha>max(m.zeroBand,2*drift), status='LOCALLY_UNSTABLE'; elseif alpha<-max(m.zeroBand,2*drift), status='LOCALLY_ASYMPTOTIC'; else, status='NEAR_MARGINAL'; end
end

function [M,E]=integrated_modal(q,types,id)
% Evaluate pre/post local stability, keeping UNKNOWN if no reliable equilibrium.
M=cell(0,13); E=cell(0,5);
for st={'PRE_PQ',load_stage_name(q)}
    s=st{1};
    try
        a=sg_audit_point(q,types,s,q.modal,[]); z=NaN; hz=NaN;
        if imag(a.osc)>1e-6, z=-100*real(a.osc)/abs(a.osc); hz=imag(a.osc)/(2*pi); end
        M(end+1,:)={id,s,a.alpha,hz,z,a.hz,a.status,a.eqerr,a.jerr,a.dir,a.drift,a.crossed,a.condV}; %#ok<AGROW>
        fprintf('  %s alpha %+.6f /s | f %.6f Hz | %s\n',s,a.alpha,a.hz,a.status);
        for j=1:numel(a.lam), E(end+1,:)={id,s,j,real(a.lam(j)),imag(a.lam(j))}; end %#ok<AGROW>
    catch ME
        M(end+1,:)={id,s,NaN,NaN,NaN,NaN,['UNKNOWN: ' ME.message],NaN,NaN,NaN,NaN,false,NaN}; %#ok<AGROW>
        fprintf('  %s UNKNOWN: %s\n',s,ME.message);
    end
end
end

function gate=integrated_modal_gate(M)
% Combine pre/post equilibrium classifications without treating unknown as stable.
s=M(:,7); gate='UNKNOWN';
if any(strcmp(s,'LOCALLY_UNSTABLE')), gate='FAIL';
elseif numel(s)==2 && all(strcmp(s,'LOCALLY_ASYMPTOTIC')), gate='PASS'; end
end

% =========================================================================
% 4. Stability criteria and clearing-duration search
% =========================================================================

function names=integrated_names()
% Integrated names.
names={'First','Multi','PLL175','Sync','Strict','Relaxed','Dynamic','DynamicStrict','DynamicRelaxed','SyncPhaseOnly','Sync020'};
end

function [e,trace]=evaluate_trial(pre,nets,p,types,pos,tc,name,cache,gate,cfg,id,keepTrace)
% Evaluate all 11 criteria once; reuse cached decisions for every search.
trace=[];
key=sweep_key('All',tc);if isKey(cache,key),c=cache(key);e=c.(name);return;end
GFM.limiter_stats('reset');
[c,raw,d,shortRaw]=fb_eval(pre,nets,p,types,pos,tc,gate,cfg,id);
v=struct('end_s',NaN,'event_s',NaN,'failed',NaN,'msg','NO_TRAJECTORY','shortFailed',NaN,'shortMsg','NOT_ASSESSED','counts',GFM.limiter_stats('get'));
if ~isempty(raw)
    v.end_s=raw.t(end)-p.fault.tStart-tc; v.event_s=raw.res.tEvent-p.fault.tStart-tc;
    v.failed=double(raw.res.failed);v.msg=raw.res.msg;
end
if ~isempty(shortRaw),v.shortFailed=double(shortRaw.res.failed);v.shortMsg=shortRaw.res.msg;end
c.termination=v;
if keepTrace && ~isempty(raw)
    trace=struct('raw',raw,'diagnostics',d,'shortRaw',shortRaw, ...
        'parameters',p,'types',types,'positions',pos,'clearing_s',tc);
end
cache(key)=c;e=c.(name);
if abs(tc-p.fault.tClear)>1e-9 && (abs(tc*10-round(tc*10))<1e-8 || isnan(e.v)),integrated_print(c);end
end

function [c,raw,d,shortRaw]=fb_eval(pre,nets,p,types,pos,tc,gate,cfg,id)
% Run a shared 20 s trial and classify all original criteria; preserve UNKNOWN outcomes.
raw=[]; d=[]; shortRaw=[];
wall=tic; c=integrated_unknown(tc,nnz(types==4),'Trial incomplete'); c.modal=gate;
try
    ta=p.fault.tStart+tc; hz=p.sweep.freqHorizon;
    [t,x,res]=fault_run(pre,nets,p,types,pos,tc,ta+hz,true);
    raw=struct('t',t,'x',x,'res',res);
    fault_clock('set',Inf); % numerical reconstruction is not ODE integration
    c.First=integrated_angle_prefix(t,x,res,p,types,pos,tc,p.fault.firstSwingHorizon,true);
    c.Multi=integrated_angle_prefix(t,x,res,p,types,pos,tc,p.fault.multiSwingHorizon,false);
    d=revision_classify(raw,p,types,pos,nets,tc,hz);
    c.angle20=d.angle; c.pll20=d.relock; c.damping=d.dampStatus; c.reason=d.reason;
    c.m=struct('rocof',d.rocof,'nadir',d.nadir,'peak',d.peak,'final',d.final,'sep',d.sep,'vmin',NaN);
    c.strict5=d.strict5; c.strict10=d.strict10; c.relaxed5=d.relaxed5; c.relaxed10=d.relaxed10;
    if height(d.late)>=3, c.late5=d.late.Mean_Hz(2); c.late10=d.late.Mean_Hz(3); end
    c.pll=d.pll;
    if ~isempty(d.pll)
        c.pllPhase=revision_and({d.pll.phaseOnly}); c.pll05=revision_and({d.pll.freq05});
        c.pll020=revision_and({d.pll.freq20}); c.pll050=revision_and({d.pll.freq50}); c.m.vmin=min([d.pll.minPostV]);
        c.PLL175=integrated_dec(revision_and({d.pll.short175}),'Fixed 1.75 s PLL tracking'); c.shortSource='LONG_PREFIX';
    elseif any(types==4)
        % Independent short PLL measurement can be recovered from an available
        % prefix, or a separate run with 200 deg runaway abort (not a PLL fail).
        if t(end)>=ta+1.75-1e-6
            c.PLL175=integrated_short(t,x,nets,p,types,pos,ta); c.shortSource='LONG_PREFIX';
        elseif cfg.shortFallback
            [ts,xs,rs]=fault_run(pre,nets,p,types,pos,tc,ta+1.75,false);
            shortRaw=struct('t',ts,'x',xs,'res',rs);
            fault_clock('set',Inf);
            if ~rs.failed && ~isfinite(rs.tEvent) && ts(end)>=ta+1.75-1e-6
                c.PLL175=integrated_short(ts,xs,nets,p,types,pos,ta); c.shortSource='INDEPENDENT_SHORT';
            else
                c.PLL175=sweep_decision(NaN,['Short PLL incomplete / rotor abort: ' rs.msg]); c.shortSource='SHORT_ABORT_OR_FAILURE';
            end
        end
    else
        c.pll20='N/A'; c.shortSource='N/A';
    end
    c.Sync=integrated_dec(d.sync,['20 s angle + PLL tracking: ' d.reason]);
    c.Strict=integrated_dec(d.strict,'20 s synchronization + strict frequency limits');
    c.Relaxed=integrated_dec(d.relaxed,'20 s synchronization + relaxed frequency limits');
    c.Dynamic=integrated_dec(revision_and({gate,d.sync,d.dampStatus}),'Pre/post modal gate + sync + damping trend');
    c.DynamicStrict=integrated_dec(revision_and({gate,d.strict,d.dampStatus}),'Dynamic screen + strict frequency');
    c.DynamicRelaxed=integrated_dec(revision_and({gate,d.relaxed,d.dampStatus}),'Dynamic screen + relaxed frequency');
    c.SyncPhaseOnly=integrated_dec(revision_and({d.angle,c.pllPhase}),'20 s angle + wrapped phase/voltage only');
    c.Sync020=integrated_dec(revision_and({d.angle,c.pll020}),'20 s angle + 0.20 Hz PLL tracking sensitivity');
catch ME
    c.reason=ME.message;
    nn=integrated_names();
    for j=1:numel(nn)
        e0=c.(nn{j}); if isnan(e0.v) && strcmp(e0.reason,'Trial incomplete'), c.(nn{j})=sweep_decision(NaN,ME.message); end
    end
    fprintf('  Trial error C%02d tc=%.6f: %s\n',id,tc,ME.message);
end
c.wall=toc(wall); fault_clock('set',Inf);
end

function c=integrated_unknown(tc,nGFL,reason)
% Integrated unknown.
c=struct('tc',tc,'wall',NaN,'angle20','UNKNOWN','pll20','UNKNOWN','pllPhase','UNKNOWN','pll05','UNKNOWN','pll020','UNKNOWN','pll050','UNKNOWN','damping','UNKNOWN','modal','UNKNOWN','shortSource','NOT_ASSESSED','strict5','UNKNOWN','strict10','UNKNOWN','relaxed5','UNKNOWN','relaxed10','UNKNOWN','m',sweep_empty_metrics(),'late5',NaN,'late10',NaN,'pll',[],'reason',reason);
names=integrated_names(); for j=1:numel(names), c.(names{j})=sweep_decision(NaN,reason); end
if nGFL==0
    c.PLL175=sweep_decision(NaN,'N/A'); c.pll20='N/A'; c.pllPhase='N/A'; c.pll05='N/A'; c.pll020='N/A'; c.pll050='N/A';
end
end

function d=integrated_dec(status,reason)
% Integrated dec.
if strcmp(status,'PASS'), v=1; elseif strcmp(status,'FAIL'), v=0; else, v=NaN; end
if strcmp(status,'N/A'), reason='N/A'; elseif isnan(v), reason=[status ': ' reason]; end
d=sweep_decision(v,reason);
end

function d=integrated_angle_prefix(t,x,res,p,types,pos,tc,hz,first)
% Prefix classification preserves legacy 2 s first-peak/10 s multi criteria.
% A later solver failure does not invalidate a complete earlier prefix.
ta=p.fault.tStart+tc; tf=p.fault.tStart; stop=ta+hz; event=isfinite(res.tEvent)&&res.tEvent<=stop+1e-8;
if ~event && t(end)<stop-1e-6, d=sweep_decision(NaN,'Incomplete angle horizon'); return; end
if event, stop=min(stop,res.tEvent); end
idx=t<=stop+1e-9; tt=t(idx); xx=x(idx,:);
if tt(end)<stop-1e-9 && t(end)>=stop
    xx=[xx;interp1(t,x,stop,'linear')]; tt=[tt;stop];
end
f=pos(types(:)~=4); sep=(max(xx(:,f),[],2)-min(xx(:,f),[],2))*180/pi;
if ~first
    d=sweep_decision(double(~event&&all(sep(tt>=tf-1e-9)<p.fault.angleLimitDeg)),'10 s angle separation criterion'); return
end
% An angle event before clearing is a failure, not an unresolved peak.
if event && stop<ta-1e-9, d=sweep_decision(0,'Angle event before clearing'); return; end
sc=sep(tt>=ta-1e-9); if isempty(sc), d=sweep_decision(NaN,'No post-clear angle samples'); return; end
k=find(cummax(sc)-sc>=p.fault.turnbackDeg,1);
if ~isempty(k), d=sweep_decision(double(max(sc(1:k))<p.fault.angleLimitDeg),'First resolved angle turnback');
elseif event || max(sc)>=p.fault.angleLimitDeg, d=sweep_decision(0,'First angle excursion reached limit');
elseif numel(sc)<2, d=sweep_decision(NaN,'First peak not resolved');
else
    nb=min(numel(sc)-1,max(1,round(.5/p.dt))); rise=sc(end)-sc(end-nb);
    if rise<=p.fault.settleDeg, d=sweep_decision(1,'Legacy first-swing settling criterion');
    else, d=sweep_decision(NaN,'First swing not resolved in 2 s'); end
end
end

function d=integrated_short(t,x,nets,p,types,pos,ta)
% Fixed post-clear interval only. This uses the exact same electrical
% tracking helper as the 20 s classifier, without bridging topology jumps.
ix=t>=ta-1e-9 & t<=ta+1.75+1e-9; tt=t(ix); xx=x(ix,:);
if isempty(tt)||tt(end)<ta+1.75-1e-6, d=sweep_decision(NaN,'Incomplete short PLL horizon'); return; end
ig=find(types(:)==4); V=complex(nan(numel(tt),numel(ig)));
for k=1:numel(tt)
    try
        [~,v,ok]=mixed_electrical_power(xx(k,:)',false,nets.post,p,pos);
        if ok && all(isfinite(v)), V(k,:)=v(p.genbus(ig)).'; end
    catch, end
end
s=cell(numel(ig),1);
for j=1:numel(ig)
    a=GFL.revision_pll_one(tt,3*ones(size(tt)),V(:,j),xx(:,pos(ig(j))),p,ta); s{j}=a.status;
end
d=integrated_dec(revision_and(s),'Independent 1.75 s PLL tracking');
end

function m = sweep_empty_metrics()
% Sweep empty metrics.
m=struct('rocof',NaN,'nadir',NaN,'peak',NaN,'final',NaN,'sep',NaN,'vmin',NaN);
end

function m = sweep_frequency(t,x,p,types,pos,tc,sep)
% Rating-weighted SG/GFM frequency, as in the original model. Use native
% sampled extrema from fault inception and an exact clearing-aligned 500 ms
% rolling window; mean of uniformly interpolated last-second frequencies.
m=sweep_empty_metrics(); f=zeros(numel(t),1); w=0;
for i=find(types(:)~=4)'
    if types(i)==1, fi=p.f0*x(:,pos(i)+1)/p.ws;
    else, fi=p.f0*(1+x(:,pos(i)+1)); end
    f=f+p.rating(i)*fi; w=w+p.rating(i);
end
f=f/w; assert(all(isfinite(f)),'Nonfinite source frequency');
tf=p.fault.tStart; ta=tf+tc; win=p.sweep.rocofWindow;
tq=(ta:p.dt:t(end)-win)'; tq=unique([tq; t(end)-win]);
assert(~isempty(tq) && tq(1)>=ta-1e-9,'Frequency horizon too short');
f1=interp1(t,f,tq,'linear'); f2=interp1(t,f,min(tq+win,t(end)),'linear');
m.rocof=max(abs(f2-f1))/win;
m.nadir=min(f(t>=tf-1e-9)); m.peak=max(f(t>=tf-1e-9));
tail=(t(end)-1:p.dt:t(end))'; tail=min(tail,t(end));
m.final=mean(interp1(t,f,tail,'linear')); m.sep=sep;
assert(all(isfinite([m.rocof m.nadir m.peak m.final])),'Nonfinite frequency metrics');
end

function d=revision_classify(raw,p,types,pos,nets,tc,hz)
% Classify full fault trajectory and reconstruct GFL PCC tracking evidence.
r=p.rev; ta=p.fault.tStart+tc; t=raw.t(:); x=raw.x;
d=struct('angle','UNKNOWN','relock','UNKNOWN','sync','UNKNOWN','strict','UNKNOWN','relaxed','UNKNOWN','dampStatus','UNKNOWN','dampedSync','UNKNOWN', ...
    'rocof',NaN,'nadir',NaN,'peak',NaN,'final',NaN,'sep',raw.res.maxSep_deg,'actualEnd',t(end)-ta,'event',raw.res.tEvent,'strict5','UNKNOWN','strict10','UNKNOWN','relaxed5','UNKNOWN','relaxed10','UNKNOWN','reason','','pll',[],'trace',table(),'damping',table(),'windows',table(),'late',table(),'switches',table());
if raw.res.failed, d.reason=raw.res.msg; return; end
if ~raw.res.stable || isfinite(raw.res.tEvent)
    d.angle='FAIL'; d.relock='NOT_ASSESSED'; d.sync='FAIL'; d.strict='FAIL'; d.relaxed='FAIL'; d.dampStatus='NOT_ASSESSED'; d.dampedSync='FAIL'; d.reason='Angle limit reached; remaining metrics not assessed'; return
end
if t(end)<ta+hz-1e-6, d.reason='Incomplete requested horizon'; return; end
d.angle='PASS';
% Reconstruct PCC phasors at each native sample. Use the postfault network
% at the exact clearing time; never differentiate across the switching event.
ig=find(types(:)==4); tf=p.fault.tStart; ia=find(t<tf-1e-9,1,'last');
if ~isempty(ig)
    assert(~isempty(ia),'Missing prefault sample');
    ix=ia:numel(t); tt=t(ix); xx=x(ix,:); stage=1+double(tt>=tf-1e-9)+double(tt>=ta-1e-9);
    V=complex(nan(numel(ix),numel(ig))); nl={nets.pre,nets.flt,nets.post};
    for k=1:numel(ix)
        try
            [~,v,ok]=mixed_electrical_power(xx(k,:)',false,nl{stage(k)},p,pos);
            if ok && all(isfinite(v)), V(k,:)=v(p.genbus(ig)).'; end
        catch, end
    end
    pl=xx(:,pos(ig)); d.pll=repmat(GFL.revision_pll_one(tt,stage,V(:,1),pl(:,1),p,ta),numel(ig),1);
    for j=1:numel(ig)
        [a,tr]=GFL.revision_pll_one(tt,stage,V(:,j),pl(:,j),p,ta);
        a.bus=p.genbus(ig(j)); a.rating=p.rating(ig(j)); d.pll(j)=a;
        tr.Bus=repmat(a.bus,height(tr),1); tr.Unit=repmat(ig(j),height(tr),1); if isempty(d.trace), d.trace=tr; else, d.trace=[d.trace;tr]; end
    end
    d.switches=revision_switch_audit(t,x,nets,p,ig,pos,tc);
    d.relock=revision_and({d.pll.status});
else
    d.relock='N/A';
end
d.sync=revision_and({d.angle,d.relock});
m=sweep_frequency(t,x,p,types,pos,tc,raw.res.maxSep_deg); d.rocof=m.rocof; d.nadir=m.nadir; d.peak=m.peak; d.final=m.final;
form=find(types(:)~=4); f=nan(numel(t),numel(form));
for j=1:numel(form)
    i=form(j); if types(i)==1, f(:,j)=p.f0*x(:,pos(i)+1)/p.ws; else, f(:,j)=p.f0*(1+x(:,pos(i)+1)); end
end
w=p.rating(form); w=w(:)/sum(w); fw=f*w;
ang=x(:,pos(form)); ang=bsxfun(@minus,ang,ang*w)*180/pi;
names=cell(numel(form),1); codes={'SG','unused','GFM','GFL'};
for j=1:numel(form), names{j}=sprintf('%s B%d',codes{types(form(j))},p.genbus(form(j))); end
sig=[fw ang bsxfun(@minus,f,fw)]; labels=[{'Weighted frequency'};strcat(names,' angle');strcat(names,' relative frequency')];
kinds=[{'Hz'};repmat({'deg'},numel(form),1);repmat({'Hz'},numel(form),1)];
[d.damping,d.windows,d.dampStatus]=revision_damping(t-ta,sig,labels,kinds,hz,r);
d.dampedSync=revision_and({d.sync,d.dampStatus});
d.late=table();
for duration=[1 5 10]
    tq=(t(end)-duration:p.dt:t(end))'; vv=interp1(t,fw,tq,'linear');
    row=table(duration,mean(vv),min(vv),max(vv),all(abs(vv-p.f0)<=p.sweep.sets(1).finalDev),'VariableNames',{'Window_s','Mean_Hz','Min_Hz','Max_Hz','InBand'});
    if isempty(d.late), d.late=row; else, d.late=[d.late;row]; end
end
d.strict=revision_joint(d.sync,m,p.sweep.sets(1),m.final,p.f0);
d.relaxed=revision_joint(d.sync,m,p.sweep.sets(2),m.final,p.f0);
d.strict5=revision_joint(d.sync,m,p.sweep.sets(1),d.late.Mean_Hz(2),p.f0);
d.strict10=revision_joint(d.sync,m,p.sweep.sets(1),d.late.Mean_Hz(3),p.f0);
d.relaxed5=revision_joint(d.sync,m,p.sweep.sets(2),d.late.Mean_Hz(2),p.f0);
d.relaxed10=revision_joint(d.sync,m,p.sweep.sets(2),d.late.Mean_Hz(3),p.f0);
d.reason='Finite-horizon criteria; damping separate; no new CCT computed';
end

function T=revision_switch_audit(t,x,nets,p,ig,pos,tc)
% Evaluate both topology phasors at the SAME continuous dynamic state.
% No differentiation or unwrap across the switching event. The jump is
% reported in its principal representation, not assumed a physical slip.
tf=p.fault.tStart; ta=tf+tc;
if tc>1e-10
    times=[tf ta]; before={nets.pre,nets.flt}; after={nets.flt,nets.post}; names={'Inception','Clearing'};
else
    times=tf; before={nets.pre}; after={nets.post}; names={'Instantaneous trip'};
end
rows=cell(0,10);
for k=1:numel(times)
    [dist,ix]=min(abs(t-times(k))); vb=nan(p.nb,1); va=vb; note='';
    if dist>1e-8
        note='Missing exact switching state';
    else
        try
            [~,vb,okb]=mixed_electrical_power(x(ix,:)',false,before{k},p,pos);
            [~,va,oka]=mixed_electrical_power(x(ix,:)',false,after{k},p,pos);
            if ~okb||~oka||any(~isfinite(vb))||any(~isfinite(va)), error('Switch network reconstruction not valid'); end
        catch ME, vb=nan(p.nb,1); va=vb; note=ME.message; end
    end
    for i=ig(:)'
        b=p.genbus(i); el=abs(vb(b))>=p.rev.historyVoltageMin&&abs(va(b))>=p.rev.historyVoltageMin&&dist<=1e-8;
        e1=NaN; e2=NaN; jump=NaN; msg=note;
        if el
            ph=x(ix,pos(i)); e1=angle(exp(1i*ph)*conj(vb(b)))*180/pi;
            e2=angle(exp(1i*ph)*conj(va(b)))*180/pi;
            jump=angle(va(b)*conj(vb(b)))*180/pi;
            msg='Same-state topology jump; excluded from branch count';
        elseif isempty(msg), msg='At least one PCC magnitude below diagnostic floor'; end
        rows(end+1,:)={b,names{k},times(k),abs(vb(b)),abs(va(b)),e1,e2,jump,el,msg}; %#ok<AGROW>
    end
end
T=cell2table(rows,'VariableNames',{'Bus','Event','Time_s','BeforeV_pu','AfterV_pu','BeforeWrapped_deg','AfterWrapped_deg','PCCPhaseJump_deg','Eligible','Note'});
end

function status=revision_and(labels)
% Revision and.
if any(strcmp(labels,'FAIL')), status='FAIL';
elseif all(ismember(labels,{'PASS','N/A'})), status='PASS';
else, status='UNKNOWN'; end
end

function status=revision_joint(sync,m,set,late,f0)
% Revision joint.
if any(~isfinite([m.rocof m.nadir m.peak late])), status=revision_and({sync,'UNKNOWN'}); return; end
freq='PASS'; if m.rocof>set.rocofPost||m.nadir<set.nadir||m.peak>set.peak||abs(late-f0)>set.finalDev, freq='FAIL'; end
status=revision_and({sync,freq});
end

function [T,W,status]=revision_damping(t,y,labels,kinds,hz,r)
% All 5 s windows are exported; last three equal windows classify the trend.
% Peak-to-peak detects bounded oscillation or drift, not eigenvalue damping.
ends=(2*r.dampWindow:r.dampWindow:hz)'; starts=ends-r.dampWindow;
rows=cell(0,5); a=nan(numel(ends),size(y,2));
for j=1:size(y,2)
    for k=1:numel(ends)
        ix=t>=starts(k)-1e-9 & t<=ends(k)+1e-9;
        if nnz(ix)>2&&all(isfinite(y(ix,j)))&&t(end)>=ends(k)-1e-6
            a(k,j)=max(y(ix,j))-min(y(ix,j));
        end
        rows(end+1,:)={labels{j},kinds{j},starts(k),ends(k),a(k,j)}; %#ok<AGROW>
    end
end
W=cell2table(rows,'VariableNames',{'Signal','Kind','Start_s','End_s','PeakToPeak'});
rows=cell(0,9); decisions=cell(size(y,2),1);
for j=1:size(y,2)
    floorVal=r.freqFloorHz; if strcmp(kinds{j},'deg'), floorVal=r.angleFloorDeg; end
    v=[NaN NaN NaN]; if size(a,1)>=3, v=a(end-2:end,j)'; end
    [trend,dec,ratio]=revision_trend(v,floorVal,r); decisions{j}=dec;
    rows(end+1,:)={labels{j},kinds{j},v(1),v(2),v(3),ratio,floorVal,trend,hz}; %#ok<AGROW>
end
T=cell2table(rows,'VariableNames',{'Signal','Kind','FirstPP','MiddlePP','LastPP','Ratio','Floor','Trend','End_s'});
status=revision_and(decisions);
end

function [trend,decision,ratio]=revision_trend(v,floorVal,r)
% Revision trend.
trend='INDETERMINATE'; decision='UNKNOWN'; ratio=NaN;
if any(~isfinite(v)), return; end
ratio=v(3)/max(v(1),eps);
if max(v(2:3))<=floorVal, trend='SETTLED'; decision='PASS';
elseif v(3)>floorVal && ratio>=r.growthRatio && v(2)>=v(1)*(1-r.trendSlack) && v(3)>=v(2)*(1-r.trendSlack)
    trend='GROWING'; decision='FAIL';
elseif ratio<=r.decayRatio && v(2)<=v(1)*(1+r.trendSlack)&&v(3)<=v(2)*(1+r.trendSlack)
    trend='DECAYING'; decision='PASS';
elseif min(v)>floorVal && ratio>r.decayRatio && ratio<r.growthRatio && max(v)/min(v)<=1.25
    trend='PERSISTENT_OR_WEAKLY_DAMPED'; decision='FAIL';
end
end

function key = sweep_key(group,tc)
% Sweep key.
key = sprintf('%s_%.9f',group,tc);
end

function d = sweep_decision(v,reason)
% 1 pass, 0 observed criterion failure, NaN indeterminate or N/A.
d=struct('v',v,'reason',reason);
end

function str = sweep_ref_label(d)
% Sweep ref label.
if d.v==1, str='PASS'; elseif d.v==0, str='FAIL';
elseif strcmp(d.reason,'N/A'), str='N/A';
elseif strcmp(d.reason,'SKIPPED'), str='SKIPPED'; else, str='UNKNOWN'; end
end

function b = sweep_blank_boundary(status)
% Sweep blank boundary.
b=struct('cct',NaN,'lo',NaN,'hi',NaN,'status',status,'reentry','NOT_CHECKED', ...
    'unknown',0,'scanComplete',false,'note','');
end

function b = sweep_boundary(fun,p,tol,extraGrid)
% Origin-connected sampled margin, plus all observed pass/fail transitions.
% Unknown points never establish physical failure or bridge a passing window.
b=sweep_blank_boundary('UNKNOWN');
if nargin<4, extraGrid=[]; end
extraGrid=extraGrid(isfinite(extraGrid) & extraGrid>=0 & extraGrid<=p.fault.cctMax);
grid=unique(round([0:p.sweep.scanStep:p.fault.cctMax,p.fault.cctMax,extraGrid(:)']*1e9)/1e9);
if p.fault.tClear>=0 && p.fault.tClear<=p.fault.cctMax
    grid=unique([grid,p.fault.tClear]);
end
v=nan(size(grid)); notes=cell(size(grid)); n=0;
ref=fun(p.fault.tClear);
for j=1:numel(grid)
    e=fun(grid(j)); v(j)=e.v; notes{j}=e.reason; n=j;
    % Even in quick mode, a later known reference pass forces continuation.
    if ~p.sweep.scanAll && e.v~=1 && ~(ref.v==1 && grid(j)<p.fault.tClear), break; end
end
v=v(1:n); grid=grid(1:n); notes=notes(1:n);
b.unknown=nnz(isnan(v)); b.scanComplete=(grid(end)>=p.fault.cctMax-1e-12);
kf=find(v==0,1); re=~isempty(kf) && any(v(kf+1:end)==1);
if re, b.reentry='YES';
elseif b.scanComplete && ~any(isnan(v)), b.reentry='NOT_OBSERVED';
else, b.reentry='NOT_FULLY_CHECKED'; end
% Refine ALL adjacent confirmed pass/fail transitions, including recovery
% transitions. The cached evaluations appear in Trial_Audit and Pass_Windows.
% Never refine across an UNKNOWN coarse point as though it were a fail.
k=find(v~=1,1); firstLo=NaN; firstHi=NaN; firstUnk='';
for j=1:numel(v)-1
    if isnan(v(j)) || isnan(v(j+1)) || v(j)==v(j+1), continue; end
    lo=grid(j); hi=grid(j+1); left=v(j); unk='';
    while hi-lo>tol
        mid=(lo+hi)/2; e=fun(mid);
        if isnan(e.v), unk=sprintf('Unknown at %.3f ms: %s',1000*mid,e.reason); break; end
        if e.v==left, lo=mid; else, hi=mid; end
    end
    if ~isempty(k) && j==k-1
        firstLo=lo; firstHi=hi; firstUnk=unk;
    end
end
if isempty(k)
    b.lo=grid(end); b.status='SEARCH_LIMIT'; b.note='All sampled trials pass; no failure observed.'; return
end
b.note=notes{k};
if k==1
    if v(k)==0
        b.hi=0;
        if re
            b.status='NONMONOTONE_ZERO_FAIL'; b.note=['Zero-duration line trip fails; later sampled pass exists. ' notes{k}];
        elseif any(isnan(v)) || ~b.scanComplete
            b.status='ZERO_FAIL_UNRESOLVED'; b.note=['Zero-duration line trip fails; later windows not excluded. ' notes{k}];
        else
            b.cct=0; b.status='FAIL_AT_ZERO';
        end
    else, b.status='UNKNOWN_AT_ZERO'; if ~isempty(kf), b.hi=grid(kf); end
    end
    return
end
b.lo=grid(k-1);
if isnan(v(k))
    % Upper bound is a confirmed failed sample, not the unknown sample.
    if ~isempty(kf), b.hi=grid(kf); end
    if contains(notes{k},'Rotor abort'), b.status='ROTOR_ABORT_LIMITED';
    else, b.status='UNKNOWN_SCAN_BRACKET'; end
    b.note=sprintf('Unknown at %.3f ms: %s',1000*grid(k),notes{k}); return
end
b.lo=firstLo; b.hi=firstHi;
if ~isempty(firstUnk), b.status='UNKNOWN_REFINEMENT'; b.note=firstUnk; return; end
b.cct=b.lo; b.status='BRACKETED';
if re, b.status='NONMONOTONE_FIRST_BRACKET';
elseif b.lo==0, b.status='BELOW_RESOLUTION'; end
end

function r=integrated_boundrow(id,name,b)
% Integrated boundrow.
r={id,name,1000*b.cct,1000*b.lo,1000*b.hi,b.status,b.reentry,b.unknown,b.scanComplete,sweep_boundary_text(b),b.note,'Sampled origin-connected margin'};
end

% =========================================================================
% 5. Essential in-memory results and console output
% =========================================================================

function out=collect_results(p,T,states,ids,isPlacement,fullSearch)
% Essential result tables only. All numeric brackets and sampled decisions
% are retained so a later plotting/report script can reconstruct the maps.
names=integrated_names(); R=T(ids,:); C=R;
for j=1:numel(names)
    R.(names{j})=repmat({'UNKNOWN'},numel(ids),1);
    C.(names{j})=repmat({'NOT_RUN'},numel(ids),1);
end
B=cell(0,12); M=cell(0,13); E=cell(0,5); F=cell(0,21);
P=cell(0,19); W=cell(0,9); A=cell(0,5); Q=cell(0,14); X=cell(0,11);
completed=false(numel(ids),1);
for row=1:numel(ids)
    id=ids(row); [cache,mm,ee,~,done,bb]=deal(states{id,:});
    M=[M;mm]; E=[E;ee]; B=[B;bb]; completed(row)=done; %#ok<AGROW>
    c=cache(sweep_key('All',p.fault.tClear));
    for j=1:numel(names), R.(names{j}){row}=sweep_ref_label(c.(names{j})); end
    F(end+1,:)={id,c.angle20,c.pll20,c.pllPhase,c.pll05,c.pll020,c.pll050, ...
        c.modal,c.damping,c.m.rocof,c.m.nadir,c.m.peak,c.m.final,c.late5,c.late10, ...
        c.m.sep,c.strict5,c.strict10,c.relaxed5,c.relaxed10,c.shortSource}; %#ok<AGROW>
    for k=1:numel(c.pll)
        a=c.pll(k);
        P(end+1,:)={id,a.bus,a.rating,a.status,a.lock,a.phaseOnly,a.freq05,a.freq20, ...
            a.freq50,a.short175,a.tailWrapped,a.tailDrift,a.minPostV,a.postBranchChanges, ...
            a.postCoverage,a.faultBranchChanges,a.faultCoverage,a.slipAssessment,a.reason}; %#ok<AGROW>
    end
    for j=1:size(bb,1), C.(bb{j,2}){row}=report_stored_boundary(bb(j,:)); end
    cs=values(cache); ts=cellfun(@(v)v.tc,cs); [ts,ord]=sort(ts); cs=cs(ord);
    for k=1:numel(cs)
        c=cs{k};
        Q(end+1,:)={id,1000*c.tc,c.angle20,c.pll20,c.pllPhase,c.pll05,c.pll020,c.pll050, ...
            c.damping,c.modal,c.m.rocof,c.m.nadir,c.m.peak,c.m.final}; %#ok<AGROW>
        if isfield(c,'termination')
            v=c.termination;
            X(end+1,:)={id,1000*c.tc,v.end_s,v.event_s,v.failed,v.msg,v.shortFailed, ...
                v.shortMsg,v.counts(1),v.counts(2),v.counts(3)}; %#ok<AGROW>
        else
            X(end+1,:)={id,1000*c.tc,NaN,NaN,NaN,c.reason,NaN,'NOT_ASSESSED',NaN,NaN,NaN}; %#ok<AGROW>
        end
    end
    for j=1:numel(names)
        nm=names{j}; ds=cell(numel(cs),1);
        for k=1:numel(cs)
            e=cs{k}.(nm); ds{k}=sweep_ref_label(e);
            A(end+1,:)={id,1000*ts(k),nm,ds{k},e.reason}; %#ok<AGROW>
        end
        if ~done, continue; end
        yes=strcmp(ds,'PASS'); l=find(yes & [true;~yes(1:end-1)]);
        r=find(yes & [~yes(2:end);true]);
        for k=1:numel(l)
            i1=l(k); i2=r(k); lt=NaN; rt=NaN; ld='NOT_SAMPLED'; rd=ld;
            if i1>1, lt=1000*ts(i1-1); ld=ds{i1-1}; end
            if i2<numel(ds), rt=1000*ts(i2+1); rd=ds{i2+1}; end
            W(end+1,:)={id,nm,k,1000*ts(i1),1000*ts(i2),lt,ld,rt,rd}; %#ok<AGROW>
        end
    end
end
R.SearchComplete=completed; C.SearchComplete=completed;
out.Cases=T(ids,:); out.Pass_at_reference=R; out.CCT_Final_ms=C;
out.CCT_Bounds=cell2table(B,'VariableNames',{'Case','Criterion','CCT_ms','LastPass_ms','Upper_ms','SearchStatus','Reentry','UnknownSamples','ScanComplete','Display','Note','Scope'});
out.Modal_All=cell2table(M,'VariableNames',{'Case','Stage','Alpha_per_s','Osc_Hz','OscDamping_pct','Equilibrium_Hz','Status','EqResidual','JacobianDrift','OneSidedDrift','EigenDrift','ActiveSetCrossing','EigenvectorCond'});
out.Eigenvalues=cell2table(E,'VariableNames',{'Case','Stage','Mode','Real_per_s','Imag_rad_s'});
out.Reference_Frequency=cell2table(F,'VariableNames',{'Case','Angle20','PLL20','PhaseOnly20','PLL005','PLL020','PLL050','ModalGate','Damping','RoCoF_Hz_s','Nadir_Hz','Peak_Hz','Late1_Hz','Late5_Hz','Late10_Hz','MaxSep_deg','Strict5','Strict10','Relaxed5','Relaxed10','PLL175_Source'});
out.Reference_PLL_by_bus=cell2table(P,'VariableNames',{'Case','Bus','Rating_MVA','Tracking20','Recovery_s','PhaseOnly','Freq005','Freq020','Freq050','Short175','TailWrapped_deg','TailMismatch_Hz','MinPostV_pu','PostBranchCandidates','PostCoverage','FaultBranchCandidates','FaultCoverage','PhaseHistory','Reason'});
out.Pass_Windows=cell2table(W,'VariableNames',{'Case','Criterion','Window','FirstPass_ms','LastPass_ms','LeftSample_ms','LeftDecision','RightSample_ms','RightDecision'});
out.Trial_Audit=cell2table(A,'VariableNames',{'Case','Clearing_ms','Criterion','Decision','Reason'});
out.Trial_Metrics=cell2table(Q,'VariableNames',{'Case','Clearing_ms','Angle20','PLL20','PhaseOnly20','PLL005','PLL020','PLL050','Damping','ModalGate','RoCoF_Hz_s','Nadir_Hz','Peak_Hz','Late1_Hz'});
out.Trial_Termination=cell2table(X,'VariableNames',{'Case','Clearing_ms','EndAfterClear_s','AngleEventAfterClear_s','LongODEFailed','LongMessage','ShortODEFailed','ShortMessage','LimiterSolves','ModelEvaluations','LimiterNonconvergence'});
% Print concise primary tables. All detailed results remain available in out.
identity={'Case','IBR_pct','GFM_of_IBR_pct'};
if isPlacement, identity=[{'Case','Assignment'},identity(2:end)]; end
study_print_table('Reference stability decisions',R(:,[identity,names]));
study_print_table('Reference frequency',out.Reference_Frequency(:,{'Case','RoCoF_Hz_s','Nadir_Hz','Peak_Hz','Late1_Hz','MaxSep_deg','ModalGate','Damping'}));
study_print_table('Local modal stability',out.Modal_All(:,{'Case','Stage','Alpha_per_s','Equilibrium_Hz','Status'}));
if fullSearch
    study_print_table('Clearing margins (ms)',C(:,[identity,names]));
    fprintf('Brackets are sampled initial-window margins, not global monotonicity.\n');
end
if ~isPlacement && numel(ids)==height(T)
    out.Minimum_GFM=integrated_minimum(R,names);
    report_minimum_table(out.Minimum_GFM);
elseif isPlacement
    out.Angle_Applicability=table(R.Case,R.Units-R.GFLUnits, ...
        (R.Units-R.GFLUnits)>=2,'VariableNames',{'Case','FormingUnits','PairwiseApplicable'});
    if fullSearch, out.Ranking_Changes=rank_changes(T,ids,out.CCT_Bounds); end
    fprintf('Placement: fixed bus dispatch, not fixed aggregate source-type dispatch.\n');
    fprintf('One-former angle tests are vacuous; inspect Angle_Applicability.\n');
end
end

function N=integrated_minimum(R,names)
% Integrated minimum.
rows=cell(0,9);
for ib=unique(R.IBR_pct)'
    ix=find(R.IBR_pct==ib); [g,ord]=sort(R.GFM_of_IBR_pct(ix)); ix=ix(ord);
    for j=1:numel(names)
        nm=names{j}; if strcmp(nm,'PLL175'), continue; end
        ds0=R.(nm); ds=ds0(ix); k=find(strcmp(ds,'PASS'),1); cand=NaN; total=NaN; mono='NOT_OBSERVED';
        unknown=~ismember(ds,{'PASS','FAIL'});
        if isempty(k)
            if any(unknown), status='INDETERMINATE'; mono='UNKNOWN'; else, status='NO_SAMPLED_PASS'; end
        else
            cand=g(k); total=ib*cand/100;
            if ib==0, cand=NaN; status='BASELINE_PASS'; elseif any(unknown(1:k-1)), status='CANDIDATE_LOWER_UNKNOWN'; else, status='MINIMUM_ON_SAMPLED_GRID'; end
            if any(strcmp(ds(k+1:end),'FAIL')), mono='YES'; elseif any(unknown), mono='UNKNOWN'; end
        end
        rows(end+1,:)={ib,nm,cand,total,status,mono,nnz(unknown),numel(ix),100}; %#ok<AGROW>
    end
end
N=cell2table(rows,'VariableNames',{'IBR_pct','Criterion','GFM_of_IBR_pct','GFM_total_pct','Verdict','Nonmonotone','UnknownCases','SampledCases','Reference_ms'});
end

function PT=rank_changes(T,ids,B)
% Compare disjoint CCT brackets, never rank UNKNOWN or zero-fail re-entry.
rows=cell(0,9);
for mix=unique(T.MixID(ids))'
    group=intersect(T.Case(T.MixID==mix),ids,'stable');
    for a=1:numel(group)-1
        for b=a+1:numel(group)
            i=group(a); k=group(b);
            [al,ah]=placement_interval(B(B.Case==i & strcmp(B.Criterion,'Sync'),:));
            [bl,bh]=placement_interval(B(B.Case==k & strcmp(B.Criterion,'Sync'),:));
            o1=placement_order(al,ah,bl,bh);
            for cn={'Strict','Relaxed','DynamicStrict','DynamicRelaxed'}
                name=cn{1};
                [al,ah]=placement_interval(B(B.Case==i & strcmp(B.Criterion,name),:));
                [bl,bh]=placement_interval(B(B.Case==k & strcmp(B.Criterion,name),:));
                o2=placement_order(al,ah,bl,bh); v='UNRESOLVED_OR_TIED';
                if any(strcmp(o1,{'A_HIGHER','B_HIGHER'})) && any(strcmp(o2,{'A_HIGHER','B_HIGHER'}))
                    if strcmp(o1,o2), v='SAME_ORDER'; else, v='DEFINITE_REVERSAL'; end
                end
                rows(end+1,:)={mix,i,k,T.Assignment{i},T.Assignment{k},name,o1,o2,v}; %#ok<AGROW>
            end
        end
    end
end
PT=cell2table(rows,'VariableNames',{'MixID','CaseA','CaseB','AssignmentA','AssignmentB','SecurityCriterion','SyncOrder','SecurityOrder','Comparison'});
end

function [lo,hi]=placement_interval(B)
% Only comparable origin-connected finite brackets. A search limit is a
% lower bound; NIW/zero failure and unknown are not ordinary finite CCTs.
lo=NaN; hi=NaN;
if isempty(B),return;end
if ismember(B.SearchStatus{1},{'BRACKETED','NONMONOTONE_FIRST_BRACKET','BELOW_RESOLUTION'}) && isfinite(B.LastPass_ms(1)) && isfinite(B.Upper_ms(1))
    lo=B.LastPass_ms(1); hi=B.Upper_ms(1);
elseif strcmp(B.SearchStatus{1},'SEARCH_LIMIT') && isfinite(B.LastPass_ms(1))
    lo=B.LastPass_ms(1); hi=Inf;
end
end

function s=placement_order(a,b,c,d)
% Placement order.
if any(isnan([a,b,c,d])),s='NOT_COMPARABLE';
elseif a>d,s='A_HIGHER';elseif c>b,s='B_HIGHER';else,s='OVERLAP_OR_TIE';end
end

function report_case_heading(T,id,stage,tc)
% Report case heading.
fprintf('\n%s\n%s | CASE %d OF %d\n',repmat('=',1,104),stage,id,height(T));
if ismember('Assignment',T.Properties.VariableNames)
    fprintf('Placement %d | Bus 1: %s | Bus 2: %s | Bus 3: %s\n',id,T.Bus1{id},T.Bus2{id},T.Bus3{id});
else
    fprintf('Penetration %d | Uniform source composition at generator buses 1, 2 and 3\n',id);
end
if T.IBR_pct(id)<1e-10
    fprintf('IBR: 0%% | GFM within IBR: N/A | GFL within IBR: N/A (all-SG baseline)\n');
else
    fprintf('IBR: %.4g%% | Within IBR: GFM %.4g%%, GFL %.4g%%\n',T.IBR_pct(id),T.GFM_of_IBR_pct(id),100-T.GFM_of_IBR_pct(id));
end
fprintf('Total installed MVA shares: SG %.4g%% | GFM %.4g%% | GFL %.4g%%\n',T.SG_pct(id),T.GFM_pct(id),T.GFL_pct(id));
if isfinite(tc), fprintf('Reference fault-clearing duration: %.3f ms\n',1000*tc); end
fprintf('%s\n',repmat('-',1,104));
end

function report_progress_header()
% Report progress header.
fprintf('  %9s | %-7s %-7s %-7s %-7s %-7s %-7s %-7s | %9s | %6s\n', ...
    'Clear ms','First','Multi','PLL175','Sync','Strict','Relaxed','Dynamic','RoCoF','Wall s');
fprintf('  %s\n',repmat('-',1,91));
end

function report_reference_metrics(c)
% Report reference metrics.
if isfinite(c.m.rocof)
    fprintf('  Frequency: RoCoF %.4f Hz/s (500 ms) | Nadir %.4f Hz | Peak %.4f Hz | Late %.4f Hz\n', ...
        c.m.rocof,c.m.nadir,c.m.peak,c.m.final);
else
    fprintf('  Frequency metrics unavailable for this trial; no numerical values inferred.\n');
end
fprintf('  Max angle separation: %.4f deg | Modal gate: %s | Damping: %s\n',c.m.sep,c.modal,c.damping);
end

function report_boundaries(B)
% Report boundaries.
fprintf('\n  CLEARING-TIME MARGINS (ms; initial sampled passing window)\n');
fprintf('  %-26s | %-29s | %10s | %10s | %s\n','Criterion','Reported margin','Last pass','Upper','Search status');
fprintf('  %s\n',repmat('-',1,108));
for j=1:size(B,1)
    fprintf('  %-26s | %-29s | %10s | %10s | %s\n',report_criterion(B{j,2}),B{j,10}, ...
        report_number(B{j,4}),report_number(B{j,5}),B{j,6});
end
end

function str=report_stored_boundary(row)
% Format using the original numeric bounds, even for older rounded logs.
b=sweep_blank_boundary(row{6}); b.cct=row{3}/1000; b.lo=row{4}/1000; b.hi=row{5}/1000;
str=sweep_boundary_text(b);
end

function str=report_number(v)
% Report number.
if isnan(v),str='--';elseif isinf(v),str=num2str(v);else,str=sprintf('%.3f',v);end
end

function str=report_criterion(name)
% Report criterion.
switch name
    case 'First',str='First swing';
    case 'Multi',str='Multi swing';
    case 'PLL175',str='PLL (1.75 s)';
    case 'Sync',str='Combined sync';
    case 'Strict',str='Sync + strict freq.';
    case 'Relaxed',str='Sync + relaxed freq.';
    case 'Dynamic',str='Sync + modal/damping';
    case 'DynamicStrict',str='Dynamic + strict freq.';
    case 'DynamicRelaxed',str='Dynamic + relaxed freq.';
    case 'SyncPhaseOnly',str='Sync (phase-only PLL)';
    case 'Sync020',str='Sync (0.2 Hz PLL)';
    otherwise,str=name;
end
end

function integrated_print(c)
% Integrated print.
fprintf('  %9.3f | %-7s %-7s %-7s %-7s %-7s %-7s %-7s | %9.3f | %6.1f\n', ...
    1000*c.tc,sweep_ref_label(c.First),sweep_ref_label(c.Multi),sweep_ref_label(c.PLL175), ...
    sweep_ref_label(c.Sync),sweep_ref_label(c.Strict),sweep_ref_label(c.Relaxed),sweep_ref_label(c.Dynamic),c.m.rocof,c.wall);
end

function report_minimum_table(N)
% Show the minimum sampled passing share, not a continuous optimum.
if isempty(N),return;end
ibs=unique(N.IBR_pct); names={'First','Multi','Sync','Strict','Relaxed','Dynamic','DynamicStrict','DynamicRelaxed','SyncPhaseOnly','Sync020'};
V=table(ibs,'VariableNames',{'IBR %'});
for j=1:numel(names)
    x=cell(numel(ibs),1);
    for k=1:numel(ibs)
        z=N(N.IBR_pct==ibs(k)&strcmp(N.Criterion,names{j}),:);
        if isempty(z),x{k}='NOT RUN';continue;end
        if strcmp(z.Verdict{1},'BASELINE_PASS'),x{k}='N/A / 0';
        elseif isfinite(z.GFM_of_IBR_pct(1))
            x{k}=sprintf('%.4g / %.4g',z.GFM_of_IBR_pct(1),z.GFM_total_pct(1));
            if strcmp(z.Nonmonotone{1},'YES'),x{k}=[x{k} '*'];end
            if strcmp(z.Verdict{1},'CANDIDATE_LOWER_UNKNOWN'),x{k}=[x{k} '?'];end
        else,x{k}=strrep(z.Verdict{1},'_',' ');end
    end
    V.(names{j})=x;
end
V.Properties.VariableNames={'IBR %','First','Multi','Sync','Strict','Relaxed','Dynamic','Dyn strict','Dyn relaxed','Phase-only','PLL 0.2Hz'};
study_print_table('Minimum sampled GFM (within IBR % / total capacity %)',V);
fprintf('  * = higher sampled GFM share can fail; ? = lower samples unresolved. See Minimum_GFM for details.\n');
end

function study_sheet(~,name,T,printIt)
% Console-only reporting for the retained synthetic checks and dispatch table.
if printIt && height(T)>0, study_print_table(name,T); end
end

function study_print_table(name,T)
% Fixed-width blocks with identifying columns repeated on continuation.
% Full source strings are never silently truncated; settings are key/value.
fprintf('\n%s\n%s\n%s\n',repmat('=',1,88),strrep(name,'_',' '),repmat('=',1,88));
n=height(T); k=width(T); hdr=T.Properties.VariableNames; cells=cell(n,k); widths=zeros(1,k);
if n==0, fprintf('  No rows available.\n'); return; end
for j=1:k
    for i=1:n
        v=T{i,j}; if iscell(v), v=v{1}; end
        if isnumeric(v) && isscalar(v)
            if isnan(v), st='--'; elseif isinf(v), st=num2str(v); else, st=sprintf('%.6g',v); end
        elseif islogical(v), st=mat2str(v);
        else, st=char(string(v)); end
        cells{i,j}=strrep(strrep(st,sprintf('\n'),' '),sprintf('\r'),' ');
    end
    widths(j)=max([numel(hdr{j});cellfun(@numel,cells(:,j))]);
end
if k==2 && strcmp(hdr{1},'Setting')
    for i=1:n, fprintf('  %-*s : %s\n',widths(1),cells{i,1},cells{i,2}); end
    return
end
keys=1;
if all(ismember({'PostZFraction','PostModel','Study'},hdr))
    keys=find(ismember(hdr,{'PostZFraction','PostModel','Study','Case','CaseA','CaseB','Criterion','SecurityCriterion'}));
elseif all(ismember({'SG_D_Setting','Device','Step_MW'},hdr)), keys=find(ismember(hdr,{'SG_D_Setting','Device','Step_MW'}));
elseif all(ismember({'SG_D_Setting','Scenario','Assignment'},hdr)), keys=find(ismember(hdr,{'SG_D_Setting','Scenario','Assignment'}));
elseif all(ismember({'IBR %','GFM/IBR %'},hdr)), keys=find(ismember(hdr,{hdr{1},'B1/B2/B3','IBR %','GFM/IBR %'}));
elseif all(ismember({'IBR_pct','Criterion'},hdr)), keys=find(ismember(hdr,{'IBR_pct','Criterion'}));
elseif all(ismember({'Case','Clearing_ms'},hdr)), keys=find(ismember(hdr,{'Case','Clearing_ms'}));
elseif all(ismember({'Mix','Criterion'},hdr)), keys=find(ismember(hdr,{'Mix','Criterion'}));
end
rest=setdiff(1:k,keys,'stable'); first=true;
while first || ~isempty(rest)
    first=false; cols=keys; used=sum(widths(keys))+3*numel(keys);
    added=0;
    while ~isempty(rest) && (used+widths(rest(1))+3<=145 || added==0)
        c=rest(1); rest(1)=[]; cols(end+1)=c; used=used+widths(c)+3; added=added+1; %#ok<AGROW>
    end
    cols=sort(cols); fmt=cell(1,numel(cols));
    for z=1:numel(cols), fmt{z}=sprintf('%%-%ds',widths(cols(z))); end
    for z=1:numel(cols), if z>1,fprintf(' | ');end;fprintf(fmt{z},hdr{cols(z)});end; fprintf('\n');
    fprintf('%s\n',repmat('-',1,sum(widths(cols))+3*(numel(cols)-1)));
    for i=1:n
        for z=1:numel(cols), if z>1,fprintf(' | ');end;fprintf(fmt{z},cells{i,cols(z)});end; fprintf('\n');
    end
    fprintf('\n');
end
end

function report_run_completed(tTotal)
% Final message with the total wall-clock time of the run.
s = toc(tTotal);
h = floor(s/3600);  mi = floor(mod(s,3600)/60);  sc = s - 3600*h - 60*mi;
fprintf('\n=========================================================\n');
fprintf('The run is completed.\n');
fprintf('Total time taken: %d h %02d min %04.1f s (%.1f s).\n', h, mi, sc, s);
fprintf('=========================================================\n');
end

% =========================================================================
% 6. Synthetic controller and numerical checks
% =========================================================================

function gfl_controller_checks(p)
% Lightweight algebraic checks for both variants, not dynamic validation.
assert(any(strcmpi(p.gfl.antiWindupMode,{'backcalc','legacy'})), 'Unknown GFL controller mode.');
assert(p.gfl.TawPQ>0 && p.gfl.TawPLL>0 && p.gfl.activeCapSmooth>=0 && ...
       p.gfl.activeCapSmooth<p.gfl.Imax, 'Invalid GFL anti-windup or smoothing settings.');
assert(p.gfl.KiPQ>0 && p.gfl.KiPLL>0,'Positive GFL integral gains required.');
modes={'legacy','backcalc'}; rows=cell(0,6);
for j=1:numel(modes)
    g=p.gfl; g.antiWindupMode=modes{j};
    x0=GFL.gfl_initialize(1,0.5*g.ratio,g);
    dx0=GFL.gfl_dynamic_rhs(0,x0,1,.5,0,g);
    eq=max(abs(dx0));
    assert(eq<1e-9,'GFL equilibrium check failed for %s',modes{j});
    maxI=0; finiteOK=true; qHold=0;
    % Sample saturated and unsaturated references over LVRT blend regions.
    for v=[.2 .4 .6 .8 .85 .9 .925 .95 1 1.1]
        for ip=[-2 -.5 0 .5 2]
            for iq=[-2 -.5 0 .5 2]
                x=x0; x(6)=ip/g.KiPQ; x(7)=iq/g.KiPQ;
                x(3)=0.5; % exercise PLL frequency saturation
                Iref=GFL.gfl_current_reference(x,v,.5,0,g);
                dx=GFL.gfl_dynamic_rhs(0,x,v,.5,0,g);
                maxI=max(maxI,abs(Iref));
                finiteOK=finiteOK && all(isfinite(dx));
                if v<=g.vQHoldLo, qHold=max(qHold,abs(dx(7))); end
            end
        end
    end
    assert(maxI<=g.Imax+1e-10 && finiteOK && qHold<1e-10,'GFL limiter/hold check failed for %s',modes{j});
    rows(end+1,:)={modes{j},eq,maxI,finiteOK,qHold,'PASS'}; %#ok<AGROW>
end
% The variants must agree exactly at a representative unsaturated point.
g1=p.gfl; g1.antiWindupMode='legacy'; g2=g1; g2.antiWindupMode='backcalc';
x=GFL.gfl_initialize(1,.5*g1.ratio,g1); x(4)=.49; x(5)=.01;
assert(max(abs(GFL.gfl_dynamic_rhs(0,x,1,.5,0,g1)-GFL.gfl_dynamic_rhs(0,x,1,.5,0,g2)))<1e-10, ...
    'GFL unsaturated RHS differs between controllers.');
T=cell2table(rows,'VariableNames',{'Controller','EquilibriumResidual','MaxTestReferenceCurrent_pu', ...
    'FiniteRHS','MaxHeldQDerivative','Status'});
fprintf('GFL algebraic checks passed; fault validation remains necessary.\n');
study_sheet(p,'GFL_Controller_Checks',T,true);
end

function study_algorithm_checks(p)
% Synthetic checks only. They test the numerical algorithms, not the IEEE
% 9-bus model's physical fidelity or its actual fault trajectories.
q=p; q.sweep.scanAll=true; q.sweep.scanStep=.05; q.fault.cctMax=.5; q.fault.tClear=.1;
f=@(t) sweep_decision(double(t<.22),'synthetic monotone');
b=sweep_boundary(f,q,.001); assert(strcmp(b.status,'BRACKETED') && b.lo<.22 && b.hi>=.22 && b.hi-b.lo<=.001);
f=@(t) sweep_decision(double(t>=.075 && t<.28),'synthetic zero-fail re-entry');
b=sweep_boundary(f,q,.001); assert(strcmp(b.status,'NONMONOTONE_ZERO_FAIL') && isnan(b.cct) && strcmp(b.reentry,'YES'));
f=@(t) sweep_decision(double(t<.12 || (t>=.24 && t<.37)),'synthetic two windows');
b=sweep_boundary(f,q,.001); assert(strcmp(b.status,'NONMONOTONE_FIRST_BRACKET') && b.lo<.12 && b.hi>=.12);
f=@(t) study_unknown_test(t);
b=sweep_boundary(f,q,.001); assert(strcmp(b.status,'UNKNOWN_SCAN_BRACKET') && isnan(b.cct) && b.lo<.2 && b.hi>=.3);
% A narrow pass window absent from the coarse grid, but found by another
% criterion's shared-cache refinement, must change the final classification.
f=@(t) sweep_decision(double(t>=.462 && t<=.466),'synthetic shared-cache window');
b=sweep_boundary(f,q,.001); assert(strcmp(b.status,'FAIL_AT_ZERO'));
b=sweep_boundary(f,q,.001,[.4625 .465625 .46875]);
assert(strcmp(b.status,'NONMONOTONE_ZERO_FAIL') && strcmp(b.reentry,'YES'));
f=@(t) sweep_decision(double(t<=.025 || (t>=.331 && t<=.332)),'synthetic late re-entry');
b=sweep_boundary(f,q,.001,[.33125 .334375]);
assert(strcmp(b.status,'NONMONOTONE_FIRST_BRACKET') && strcmp(b.reentry,'YES'));
% Two Thevenin GFMs at a common loaded bus: different EMFs and MVA bases.
% Force VI operation and exercise coupled solution; then force CSA using
% a lower Imax in this synthetic check ONLY. Production parameters unchanged.
q=p; q.ng=2; q.nb=1; q.genbus=[1;1]; q.rating=[40;120]; q.rg.solveMode='safeguarded';
ratio=q.rating(:)/q.Sbase; z=(q.rg.Rc+1i*q.rg.Xc)./ratio; yg=1./z;
net=struct('Ynn',sum(yg)+2-1i,'Yg',yg,'Zsrc',z,'types',[3;3],'loadIdx',[],'linear',true);
E=[1.18;1.03*exp(-.3i)]; B0=0; S=0; v0=(sum(yg.*E))/net.Ynn; m0=abs(yg.*(E-v0))./ratio;
[V,I,m,ok,~]=GFM.gfm_limited_solve(net,E,B0,S,m0,v0,q);
assert(ok && all(isfinite(V)) && max(m)<=q.rg.Imax+1e-7 && abs(sum(I)-(2-1i)*V)<1e-8,'Coupled VI/CSA check failed.');
q.rg.Imax=.7; % synthetic CSA stress only
[V,I,m,ok,~]=GFM.gfm_limited_solve(net,E,B0,S,m0,v0,q);
assert(ok && max(m)<=q.rg.Imax+1e-7 && abs(sum(I)-(2-1i)*V)<1e-8,'CSA stress check failed.');
T=table({'Monotone bracket';'Zero-fail re-entry';'Disconnected windows';'Unknown handling'; ...
    'Shared-cache zero-fail re-entry';'Shared-cache late re-entry';'Coupled VI network';'CSA stress'}, ...
    repmat({'PASS'},8,1),'VariableNames',{'Check','Status'});
study_sheet(p,'Algorithm_Checks',T,true);
end

function d = study_unknown_test(t)
% Study unknown test.
if t>=.2 && t<.3, d=sweep_decision(NaN,'synthetic unknown');
else, d=sweep_decision(double(t<.2),'synthetic known'); end
end

function modal_selftests(p)
% Modal selftests.
A=[.02 -12;12 .02]; f=@(x) A*x; J=modal_fd(f,[0;0],1e-5); assert(norm(J-A,inf)<1e-10); l=eig(J); assert(all(real(l)>0));
A=[-.1 -12;12 -.1]; l=eig(A); assert(all(real(l)<0));
[Q,D]=eig(A); W=Q\eye(2); assert(norm(W*Q-eye(2),'fro')<1e-12); assert(abs(sum(Q(:,1).*W(1,:).')-1)<1e-12);
assert(norm(modal_match([1+2i;1-2i],[1-2i;1+2i])-[1+2i;1-2i])<1e-12);
t=(0:.01:10)'; [s,f,r2]=modal_fit(t,exp((-.1+12i)*t)); assert(abs(s+.1)<1e-10 && abs(f-12/(2*pi))<1e-10 && r2>.999);
x=[.3;2;.6;4]; a=modal_reduce(x,[1;3],1,[2;3;4]); x([1 3])=x([1 3])+2; b=modal_reduce(x,[1;3],1,[2;3;4]); assert(norm(a-b)<1e-12);
study_sheet(p,'Modal_Algorithm_Checks',table({'Central Jacobian';'Stable/unstable eigenvalues';'Biorthogonal participation';'Eigenvalue matching';'Modal trajectory fit';'Common angle rotation'},repmat({'PASS'},6,1),'VariableNames',{'Check','Status'}),true);
end

function revision_selftests(p)
% Actual MATLAB synthetic tests on the same helpers used by the study.
t=(-.2:.002:2)'; ta=0; st=1+double(t>=-.1)+double(t>=0); v=ones(size(t));
pl=zeros(size(t)); pl(st==3)=-2*pi; % integer offset at topology change
[a,~]=GFL.revision_pll_one(t,st,v,pl,p,ta); assert(strcmp(a.status,'PASS') && strcmp(a.legacy,'FAIL') && a.postBranchChanges==0,'Phase branch equivalence test failed');
pl=2*pi*.5*max(t,0); [a,~]=GFL.revision_pll_one(t,st,v,pl,p,ta); assert(strcmp(a.status,'FAIL'),'Persistent relative drift test failed');
pl=zeros(size(t)); v(st==3)=.3; [a,~]=GFL.revision_pll_one(t,st,v,pl,p,ta); assert(strcmp(a.status,'FAIL'),'Low voltage eligibility test failed');
v=ones(size(t)); v(t>1.6)=NaN; [a,~]=GFL.revision_pll_one(t,st,v,pl,p,ta); assert(strcmp(a.status,'UNKNOWN'),'Missing data test failed');
% Continuous full relative rotation produces a branch candidate, whereas
% an instantaneous principal-angle branch change at clearing does not.
v=ones(size(t)); pl=-2*pi*min(max(t,0)/.5,1); [a,~]=GFL.revision_pll_one(t,st,v,pl,p,ta); assert(strcmp(a.status,'PASS') && a.postBranchChanges>=1,'Relock after rotation test failed');
[~,z]=revision_trend([3 4 5],.5,p.rev); assert(strcmp(z,'FAIL'));
[~,z]=revision_trend([3 2 1],.5,p.rev); assert(strcmp(z,'PASS'));
[~,z]=revision_trend([3 3 3],.5,p.rev); assert(strcmp(z,'FAIL'));
[~,z]=revision_trend([.1 .1 .1],.5,p.rev); assert(strcmp(z,'PASS'));
[~,z]=revision_trend([3 NaN 2],.5,p.rev); assert(strcmp(z,'UNKNOWN'));
T=table({'2pi equivalence/no switching slip';'Persistent relative frequency mismatch';'Low-voltage lock eligibility';'Missing data unknown';'Relock after continuous rotation';'Growing amplitude';'Decaying amplitude';'Persistent amplitude';'Settled amplitude';'Missing damping window'},repmat({'PASS'},10,1),'VariableNames',{'Check','Status'});
study_sheet(p,'New_Criterion_Checks',T,true);
end

function integrated_selftests(p)
% Verify aggregation and horizon interpretation without changing the plant.
assert(strcmp(revision_and({'PASS','N/A','PASS'}),'PASS'));
assert(strcmp(revision_and({'UNKNOWN','FAIL'}),'FAIL'));
a=integrated_dec('NOT_ASSESSED','angle stop'); assert(isnan(a.v));
M=cell(2,13); M(:,7)={'LOCALLY_ASYMPTOTIC';'LOCALLY_ASYMPTOTIC'}; assert(strcmp(integrated_modal_gate(M),'PASS'));
M{2,7}='LINEARIZATION_CAUTION'; assert(strcmp(integrated_modal_gate(M),'UNKNOWN'));
M{1,7}='LOCALLY_UNSTABLE'; assert(strcmp(integrated_modal_gate(M),'FAIL'));
% Synthetic two-source trajectory: early turnback, angle failure after 2 s.
ta=p.fault.tStart+.1; t=(p.fault.tStart:p.dt:ta+3)'; x=zeros(numel(t),2); x(:,2)=interp1([t(1),ta,ta+.5,ta+1,ta+3],[0,0,30,10,180],t,'linear')*pi/180;
res=struct('tEvent',ta+3,'failed',false); ty=[1;3]; pos=[1;2];
a=integrated_angle_prefix(t,x,res,p,ty,pos,.1,2,true); b=integrated_angle_prefix(t,x,res,p,ty,pos,.1,10,false); assert(a.v==1 && b.v==0);
res.tEvent=NaN; res.failed=true; b=integrated_angle_prefix(t,x,res,p,ty,pos,.1,10,false); assert(isnan(b.v));
T=table({'N/A PLL vacuity';'Known failure dominates unknown';'Not-assessed not failure';'Modal pass';'Modal caution unknown';'Modal instability fail';'First-prefix versus later event';'Incomplete multi horizon unknown'},repmat({'PASS'},8,1),'VariableNames',{'Check','Status'});
study_sheet(p,'Integrated_Checks',T,true);
end

function txt = sweep_boundary_text(b)
% Sweep boundary text.
if strcmp(b.status,'SEARCH_LIMIT'), txt=sprintf('>=%.3f ms',1000*b.lo);
elseif strcmp(b.status,'BELOW_RESOLUTION'), txt=sprintf('<%.3f ms',1000*b.hi);
elseif strcmp(b.status,'NONMONOTONE_ZERO_FAIL'), txt='NO INITIAL WINDOW';
elseif strcmp(b.status,'NONMONOTONE_FIRST_BRACKET'), txt=sprintf('%.3f ms (first window)',1000*b.cct);
elseif strcmp(b.status,'ZERO_FAIL_UNRESOLVED'), txt='ZERO FAIL / UNKNOWN';
elseif strcmp(b.status,'ROTOR_ABORT_LIMITED'), txt='ROTOR ABORT LIMITED';
elseif isfinite(b.cct), txt=sprintf('%.3f ms',1000*b.cct);
elseif strcmp(b.status,'N/A') || strcmp(b.status,'SKIPPED'), txt=b.status;
else, txt='UNKNOWN'; end
end

