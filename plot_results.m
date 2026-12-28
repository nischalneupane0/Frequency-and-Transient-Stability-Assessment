% PLOT_RESULTS.M  Pre-penetration benchmark figures for the SG/GFM/GFL project.
% MATLAB R2020a+ and MATPOWER. Keep Main.m, SG.m, GFM.m, GFL.m and this file
% in the same directory. Type plot_results in the Command Window or press Run.
% By default this script runs Main('benchmark') and generates benchmark
% figures (zoom and full-horizon views). There is no penetration sweep or placement study, and no need
% to pre-create a result variable or MAT file. Existing model equations and
% parameters are not changed. Run in a second session if Main is busy.
% Optional: to plot an existing MAT checkpoint or console log instead,
% edit plotInputFile__ below; leave it empty to run the benchmark directly.
% Outputs: plots/ beside this script, vector PDF/SVG, 600 dpi PNG, FIG.
% Benchmark compares published scalar metrics, not independent EMT validation.

plotInputFile__ = ''; % Default: run the benchmark. Optional: 'StudyResults.mat'
plotRoot__ = fileparts(mfilename('fullpath'));
if isempty(plotRoot__), plotRoot__ = pwd; end
plotOut__ = fullfile(plotRoot__,'plots');
if ~isfolder(plotOut__), mkdir(plotOut__); end

if isempty(plotInputFile__)
    % Run only the original benchmark driver. Keep waveforms for figures;
    % controller self-tests need not be repeated in this plotting run.
    plotFiles__ = {'Main.m','SG.m','GFM.m','GFL.m'};
    for plotJ__=1:numel(plotFiles__)
        assert(isfile(fullfile(plotRoot__,plotFiles__{plotJ__})), ...
            'Missing project dependency next to this script: %s',plotFiles__{plotJ__});
    end
    assert(strcmpi(fileparts(which('Main')),plotRoot__), ...
        'Set the MATLAB Current Folder to the directory containing Main.m and plot_results.m.');
    fprintf('Running benchmark only (no penetration or placement sweep)...\n');
    plotBenchRun__ = Main('benchmark',struct('KeepReferenceTraces',true,'RunChecks',false));
    plotB__ = pb_extract(plotBenchRun__);
    assert(~isempty(plotB__),'Main did not return the expected benchmark results.');
    plotSource__ = 'Main(''benchmark'') (local project models; checks not rerun)';
else
    plotPath__ = char(plotInputFile__);
    if ~isfile(plotPath__), plotPath__ = fullfile(plotRoot__,plotPath__); end
    [plotB__,plotSource__] = pb_load_file(plotPath__);
end

pb_make_figures(plotB__,plotOut__,plotSource__);
fprintf('\nBenchmark figures exported to: %s\n',plotOut__);
% Remove only temporary plotting variables; preserve the user's workspace.
clear plotInputFile__ plotRoot__ plotOut__ plotB__ plotSource__ plotPath__ plotFiles__ plotJ__ plotBenchRun__

function b=pb_extract(s)
b=[];
if ~isstruct(s)||~isscalar(s), return; end
if isfield(s,'Benchmark') && isstruct(s.Benchmark), s=s.Benchmark; end
if isfield(s,'TableII') && isfield(s,'TableVI') && istable(s.TableII) && istable(s.TableVI), b=s; end
end

function [b,source]=pb_load_file(path)
assert(isfile(path),'Benchmark source not found: %s',path);
[~,~,ext]=fileparts(path);
if strcmpi(ext,'.mat')
    % Only load the relevant result variable instead of reading arbitrary variables.
    w=whos('-file',path); names={w.name};
    if ismember('results',names), S=load(path,'results'); b=pb_extract(S.results);
    else
        b=[]; hit=0;
        for j=find(strcmp({w.class},'struct'))
            S=load(path,w(j).name); q=pb_extract(S.(w(j).name));
            if ~isempty(q), b=q; hit=hit+1; end
        end
        assert(hit<=1,'MAT file contains multiple benchmark structures. Save just the desired result variable.');
    end
    assert(~isempty(b),'MAT file does not contain Benchmark.TableII and Benchmark.TableVI.');
elseif any(strcmpi(ext,{'.txt','.log'}))
    b=pb_read_console(path);
else
    error('PlotBenchmark:Format','Use a saved MAT file or MATLAB text console log.');
end
source=path;
end

function b=pb_read_console(path)
% Parse the split-width, pipe-delimited tables printed by Main / older driver.
% Identify each section by exact column names; join by physics case keys.
L=splitlines(string(fileread(path)));
a=pb_console_block(L,{'SG_D_Setting','Device','Step_device_pu','Kenyon_RoCoF_Hz_s','Model_RoCoF_Hz_s','Kenyon_Nadir_Hz'});
c=pb_console_block(L,{'SG_D_Setting','Device','Step_MW','Model_Nadir_Hz','Kenyon_Final_Hz','Model_Final_Hz','Status'});
d=pb_console_block(L,{'SG_D_Setting','Scenario','Assignment','Kenyon_RoCoF_Hz_s','Model_RoCoF_Hz_s','Kenyon_Nadir_Hz'});
e=pb_console_block(L,{'SG_D_Setting','Scenario','Assignment','Model_Nadir_Hz','Model_Final_Hz'});
% The displayed console may contain rounded numbers: retain that precision.
a=pb_types(a); c=pb_types(c); d=pb_types(d); e=pb_types(e);
keys={'SG_D_Setting','Device','Step_MW'};
assert(ismember('Step_MW',a.Properties.VariableNames),'Missing Table II Step_MW column.');
b.TableII=pb_merge(a,c,keys,{'Model_Nadir_Hz','Kenyon_Final_Hz','Model_Final_Hz','Status'});
keys={'SG_D_Setting','Scenario','Assignment'};
b.TableVI=pb_merge(d,e,keys,{'Model_Nadir_Hz','Model_Final_Hz'});
assert(height(b.TableII)==height(a)&&height(b.TableVI)==height(d),'Console benchmark tables do not join uniquely; use a MAT file.');
% Status may be printed in a separate split block for Table VI.
try
    s=pb_types(pb_console_block(L,{'SG_D_Setting','Scenario','Assignment','Status'}));
    b.TableVI=pb_merge(b.TableVI,s,keys,{'Status'});
catch
    b.TableVI.Status=repmat("UNVERIFIED_STATUS",height(b.TableVI),1);
end
b.TracesII={}; b.TracesVI={};
warning('PlotBenchmark:Console','Using rounded scalar values from console output. Time-domain traces are unavailable; no waveform will be fabricated.');
end

function T=pb_console_block(L,required)
T=table();
for i=1:numel(L)
    if ~contains(L(i),'|'), continue; end
    h=cellstr(strtrim(split(L(i),'|')))';
    if ~all(ismember(required,h)), continue; end
    rows=strings(0,numel(h));
    for j=i+1:numel(L)
        s=strtrim(L(j));
        if strlength(s)==0 || all(char(s)=='-')
            if isempty(rows), continue; else, break; end
        end
        if ~contains(s,'|'), break; end
        r=strtrim(split(s,'|'))';
        if numel(r)~=numel(h)||~isfinite(str2double(r(1))), break; end
        rows(end+1,:)=r; %#ok<AGROW>
    end
    if ~isempty(rows), T=array2table(rows,'VariableNames',h); end
end
assert(~isempty(T),'Console log missing benchmark block containing %s.',strjoin(required,', '));
end

function T=pb_merge(T,U,keys,cols)
cols=setdiff(cols,T.Properties.VariableNames,'stable');
if ~isempty(cols), T=innerjoin(T,U(:,[keys,cols]),'Keys',keys); end
end

function T=pb_types(T)
textCols={'Device','Scenario','Assignment','Status','StepScope'};
for j=1:width(T)
    n=T.Properties.VariableNames{j};
    if ~ismember(n,textCols), T.(n)=str2double(string(T.(n))); end
end
end

function pb_make_figures(B,out,source)
I=B.TableII; N=B.TableVI;
reqI={'SG_D_Setting','Device','Step_device_pu','Step_MW','Kenyon_RoCoF_Hz_s','Model_RoCoF_Hz_s','Kenyon_Nadir_Hz','Model_Nadir_Hz','Kenyon_Final_Hz','Model_Final_Hz'};
reqN={'SG_D_Setting','Scenario','Assignment','Kenyon_RoCoF_Hz_s','Model_RoCoF_Hz_s','Kenyon_Nadir_Hz','Model_Nadir_Hz','Model_Final_Hz'};
assert(all(ismember(reqI,I.Properties.VariableNames)),'TableII columns do not match benchmark implementation.');
assert(all(ismember(reqN,N.Properties.VariableNames)),'TableVI columns do not match benchmark implementation.');
assert(height(I)==20 && height(N)==8,'Expected 20 isolated and 8 network benchmark rows; incomplete or different study.');
Ds=[.001 5]; steps=[.05 .10]; dev=["SG H=4","SG H=3","SG H=2","SG H=1","GFM"]; cases=["A","B","C","D"];
% Dark, color-vision-friendly palette plus distinct line patterns.
colors=[0.00 .37 .62; .76 .27 .05; .00 .46 .34; .40 .20 .58; .14 .14 .14];
styles={'-','--','-.',':','-'};
% Key rows, not row ordering, are used for all metric plots.
for k=1:2
    for s=1:2, pb_rows(I,Ds(k),steps(s),'Device',dev); end
    pb_rows(N,Ds(k),NaN,'Scenario',cases);
end
fprintf('\nSource: %s\n',source);
% The panels use fixed inner-axis positions and a reserved legend strip;
% this prevents titles, ticks and legends from competing for plot space.
% Export both views: zoomed response for presentation/inspection and full
% horizon with matched y scales for scientifically fair damping comparison.
viewWindows={[-.35 8.1],[-1 20.3]};
viewNames={'Zoom','Full'};
if isfield(B,'TracesII')&&iscell(B.TracesII)&&numel(B.TracesII)==height(I)&&any(cellfun(@pb_valid_trace,B.TracesII))
    devLabels={'SG, H = 4 s','SG, H = 3 s','SG, H = 2 s','SG, H = 1 s','GFM'};
    for v=1:2
        win=viewWindows{v}; f=pb_fig(18.8,14.4); axset=gobjects(2,2); available=false(1,numel(dev));
        for k=1:2
            for stepIndex=1:2
                ax=pb_panel(f,2,k,stepIndex); axset(k,stepIndex)=ax;
                ix=pb_rows(I,Ds(k),steps(stepIndex),'Device',dev);
                available=available | pb_traces(ax,B.TracesII,ix,devLabels,colors,styles,5);
                pb_panel_title(ax,char(96+(k-1)*2+stepIndex),sprintf('D_{SG} = %g; step = %.2f p.u.',Ds(k),steps(stepIndex)));
                if k==1, xlabel(ax,''); end
            end
        end
        if v==1
            % Independent vertical limits expose small damped oscillations.
            for k=1:numel(axset), pb_trace_limits(axset(k),win); end
        else
            % Compare damping at each load-step size on a common scale.
            for stepIndex=1:2, pb_trace_limits(axset(:,stepIndex),win); end
        end
        pb_trace_legend(axset(1,1),devLabels,colors,styles,available,3);
        pb_export(f,out,['01_Isolated_Frequency_Response_' viewNames{v}]);
    end
else
    fprintf('Skipped 01: isolated-device waveforms were not saved.\n');
end
labels={'SG / SG / SG','GFM / SG / SG','GFM / GFM / SG','GFM / GFM / GFM'};
if isfield(B,'TracesVI')&&iscell(B.TracesVI)&&numel(B.TracesVI)==height(N)&&any(cellfun(@pb_valid_trace,B.TracesVI))
    for v=1:2
        win=viewWindows{v}; f=pb_fig(18.8,9.1); axset=gobjects(1,2); available=false(1,numel(cases));
        for k=1:2
            ax=pb_panel(f,1,1,k); axset(k)=ax; ix=pb_rows(N,Ds(k),NaN,'Scenario',cases);
            available=available | pb_traces(ax,B.TracesVI,ix,labels,colors,styles,5);
            pb_panel_title(ax,char(96+k),sprintf('D_{SG} = %g',Ds(k)));
        end
        if v==1
            for k=1:numel(axset), pb_trace_limits(axset(k),win); end
        else
            pb_trace_limits(axset,win);
        end
        pb_trace_legend(axset(1),labels,colors,styles,available,2);
        pb_export(f,out,['02_NineBus_Frequency_Response_' viewNames{v}]);
    end
else
    fprintf('Skipped 02: nine-bus waveforms were not saved.\n');
end
% Separate step sizes: do not quietly compare 10 MW with a paper-stated 20 MW step.
metrics={'RoCoF_Hz_s','Nadir_Hz','Final_Hz'};
ylabels={'Max |RoCoF| (Hz/s)','Frequency nadir (Hz)','Final mean frequency (Hz)'};
metricDev={'SG, 4 s','SG, 3 s','SG, 2 s','SG, 1 s','GFM'}; metricTitles={'RoCoF','Nadir','Late frequency'};
for s=1:2
    f=pb_fig(18.8,14.4); ids0=pb_rows(I,Ds(1),steps(s),'Device',dev); ids5=pb_rows(I,Ds(2),steps(s),'Device',dev);
    for j=1:3
        ax=pb_panel(f,2,ceil(j/2),1+mod(j-1,2));
        h=pb_compare(ax,I,ids0,ids5,metrics{j},metricDev);
        ylabel(ax,ylabels{j}); pb_panel_title(ax,char(96+j),metricTitles{j});
        xtickangle(ax,20); pb_pad_y(ax);
        if j==1, legAx=ax; legH=h; end
    end
    ax=pb_panel(f,2,2,2); axis(ax,'off');
    scope={'Historical 10 MW step;', 'published reference uses a different step.'};
    if s==2, scope={'Paper-stated 0.10 device p.u. step;', '20 MW load increase.'}; end
    text(ax,.03,.83,sprintf('Load step: %.2f p.u.',steps(s)),'Units','normalized','VerticalAlignment','top','FontSize',11,'FontWeight','bold','FontName','Times New Roman');
    text(ax,.03,.65,[scope,{'','Reference: Kenyon et al., Table II.','D_{SG} = 0.001 and 5: study settings,','not calibrated plant parameters.'}],'Units','normalized','VerticalAlignment','top','FontSize',9.5,'FontName','Times New Roman','Interpreter','tex');
    pb_legend(legAx,legH,{'Kenyon (published)','Model D_{SG} = 0.001','Model D_{SG} = 5'},3,'tex');
    if s==1, name='03_Isolated_Metrics_10MW'; else, name='04_Isolated_Metrics_20MW'; end
    pb_export(f,out,name);
end
% Table VI has no published comparable final-frequency or model damping metric.
f=pb_fig(18.8,9.1); ids0=pb_rows(N,Ds(1),NaN,'Scenario',cases); ids5=pb_rows(N,Ds(2),NaN,'Scenario',cases);
metricLabels={'SG/SG/SG','GFM/SG/SG','GFM/GFM/SG','GFM/GFM/GFM'};
for j=1:2
    ax=pb_panel(f,1,1,j); h=pb_compare(ax,N,ids0,ids5,metrics{j},metricLabels);
    ylabel(ax,ylabels{j}); pb_panel_title(ax,char(96+j),metricTitles{j}); xtickangle(ax,25); pb_pad_y(ax);
    if j==1, legAx=ax; legH=h; end
end
pb_legend(legAx,legH,{'Kenyon (published)','Model D_{SG} = 0.001','Model D_{SG} = 5'},3,'tex');
pb_export(f,out,'05_NineBus_Benchmark_Metrics');
% Model-only final-frequency and signed error relative to published values.
f=pb_fig(18.8,9.1); ax=pb_panel(f,1,1,1); x=1:4; legH=gobjects(1,2); legAx=ax;
for k=1:2
    ix=pb_rows(N,Ds(k),NaN,'Scenario',cases); y=pb_metric(N,ix,'Model_Final_Hz');
    mk={'o','s'}; legH(k)=line(ax,x+(k-1.5)*.19,y,'LineStyle','none','Marker',mk{k},'Color',colors(k,:),'MarkerFaceColor',colors(k,:),'MarkerSize',6,'DisplayName',sprintf('Model D_{SG}=%g',Ds(k)));
end
set(ax,'XTick',x,'XTickLabel',metricLabels,'XLim',[.5 4.5]); xtickangle(ax,25); ylabel(ax,'Final mean frequency (Hz)'); pb_panel_title(ax,'a','Model only'); pb_pad_y(ax);
ax=pb_panel(f,1,1,2);
for k=1:2
    ix=pb_rows(N,Ds(k),NaN,'Scenario',cases); y=pb_metric(N,ix,'Model_RoCoF_Hz_s'); ref=double(N.Kenyon_RoCoF_Hz_s(ix)); ref=ref(:).';
    err=100*(y./ref-1);
    mk={'o','s'}; line(ax,x+(k-1.5)*.19,err,'LineStyle','none','Marker',mk{k},'Color',colors(k,:),'MarkerFaceColor',colors(k,:),'MarkerSize',6,'DisplayName',sprintf('D_{SG}=%g',Ds(k)));
end
line(ax,[.5 4.5],[0 0],'Color',[.4 .4 .4],'LineStyle',':','HandleVisibility','off');
set(ax,'XTick',x,'XTickLabel',metricLabels,'XLim',[.5 4.5]); xtickangle(ax,25); ylabel(ax,'RoCoF relative difference (%)'); pb_panel_title(ax,'b','Model vs. published metric'); pb_pad_y(ax);
pb_legend(legAx,legH,{'Model D_{SG} = 0.001','Model D_{SG} = 5'},2,'tex');
pb_export(f,out,'06_NineBus_Final_and_RoCoF_Difference');
% Store provenance and limitations alongside plots.
noteFile=fullfile(out,'Benchmark_figure_notes.txt'); ni=1;
while isfile(noteFile), noteFile=fullfile(out,sprintf('Benchmark_figure_notes_%02d.txt',ni)); ni=ni+1; end
fid=fopen(noteFile,'w');
if fid>=0
    fprintf(fid,'Data source: %s\n',source);
    fprintf(fid,'Scope: pre-penetration benchmark only; no IBR penetration or placement simulation.\n');
    fprintf(fid,'Kenyon et al., DOI 10.1109/JSYST.2023.3257284; benchmark Tables II and VI.\n');
    fprintf(fid,'Table II: both historical 10 MW (0.05 pu) and paper-stated 20 MW (0.10 pu) results; keep distinct.\n');
    fprintf(fid,'Table VI: 31.5 MW + 11.5 MVAr at MATPOWER bus 5; intact network.\n');
    fprintf(fid,'Benchmark RoCoF is 100 ms rolling; do not conflate with 500 ms fault-study RoCoF.\n');
    fprintf(fid,'D=0.001 and D=5 are study settings; neither calibrated here. VSM and default MATPOWER network differ from paper.\n');
    fprintf(fid,'No reference waveforms reconstructed, no independent EMT validation claimed, and no unsupported damping comparison.\n');
    fprintf(fid,'Full-horizon frequency plots share y-axis limits across matched load-step cases. Zoomed panels use independent y-limits and show the first 8 seconds. Legends are outside data panels, with distinct long swatches and bold panel indices.\n');
    fprintf(fid,'Missing metrics remain NaN; missing waveforms not fabricated. Console logs contain rounded values.\n');
    fclose(fid);
end
end

function ix=pb_rows(T,D,step,key,labels)
ix=zeros(1,numel(labels));
for j=1:numel(labels)
    mask=abs(double(T.SG_D_Setting)-D)<1e-8 & string(T.(key))==labels(j);
    if isfinite(step), mask=mask & abs(double(T.Step_device_pu)-step)<1e-8; end
    q=find(mask); assert(numel(q)==1,'Missing or duplicate benchmark row: %s; D=%g; step=%g',char(labels(j)),D,step); ix(j)=q;
end
end

function tf=pb_valid_trace(s)
tf=isstruct(s)&&isscalar(s)&&isfield(s,'t')&&isfield(s,'f')&&isvector(s.t)&&isvector(s.f)&&numel(s.t)==numel(s.f)&&numel(s.t)>=2&&all(isfinite(s.t(:)))&&all(isfinite(s.f(:)))&&all(diff(s.t(:))>0);
end

function available=pb_traces(ax,tr,ix,labels,colors,styles,event)
available=false(1,numel(ix));
for j=1:numel(ix)
    s=tr{ix(j)};
    if ~pb_valid_trace(s), warning('PlotBenchmark:MissingTrace','Missing or invalid trace: %s',labels{j}); continue; end
    % t=0 is disturbance inception, not simulation start.
    line(ax,s.t(:)-event,s.f(:),'Color',colors(j,:),'LineStyle',styles{j},'LineWidth',1.35,'DisplayName',labels{j});
    available(j)=true;
end
xlabel(ax,'Time after load step (s)'); ylabel(ax,'Frequency (Hz)');
xlim(ax,[-1 20.3]); xticks(ax,0:5:20);
if ~any(available)
    text(ax,.5,.5,'No valid saved traces','Units','normalized','HorizontalAlignment','center','FontSize',9);
end
end

function pb_trace_limits(axs,win)
% Only data inside the displayed time window set the y limits. The original
% trace is still retained unchanged in the figure object.
y=[];
for k=1:numel(axs), y=[y;pb_line_y(axs(k),win)]; end %#ok<AGROW>
if isempty(y), return; end
lim=pb_padded_limits(y);
for k=1:numel(axs)
    ax=axs(k); xlim(ax,win); ylim(ax,lim);
    if win(2)<10, xticks(ax,0:2:8); else, xticks(ax,0:5:20); end
    line(ax,[0 0],lim,'LineStyle',':','Color',[.62 .62 .62],'LineWidth',.7,'HandleVisibility','off');
end
end

function y=pb_line_y(ax,win)
y=[]; h=findobj(ax,'Type','line');
for k=1:numel(h)
    yy=get(h(k),'YData'); xx=get(h(k),'XData'); yy=yy(:); xx=xx(:);
    valid=isfinite(yy);
    if nargin>1, valid=valid & isfinite(xx) & xx>=win(1) & xx<=win(2); end
    y=[y;yy(valid)]; %#ok<AGROW>
end
y=y(:);
end

function lim=pb_padded_limits(y)
lo=min(y); hi=max(y); span=hi-lo;
if span<1e-10, span=max(0.02,abs(lo)*.002); end
lim=[lo-.055*span hi+.055*span];
end

function pb_pad_y(ax)
y=pb_line_y(ax);
if ~isempty(y), ylim(ax,pb_padded_limits(y)); end
end

function pb_trace_legend(ax,labels,colors,styles,available,cols)
% Draw empty proxy lines in the first panel so the single legend includes
% every series that actually exists in at least one of the panels.
h=gobjects(1,nnz(available)); j=0;
for k=find(available)
    j=j+1; h(j)=line(ax,NaN,NaN,'Color',colors(k,:),'LineStyle',styles{k},'LineWidth',1.6);
end
if j>0, pb_legend(ax,h,labels(available),min(cols,j),'none'); end
end

function pb_legend(ax,h,labels,cols,interpreter)
% Use a manually reserved strip below the entire figure. The inside legend
% location at creation does not shrink the axes; its final position is manual.
pos=ax.Position;
lg=legend(ax,h,labels,'Location','south','Orientation','horizontal','NumColumns',cols,'Box','off','FontName','Times New Roman','FontSize',10,'Interpreter',interpreter,'AutoUpdate','off');
if isprop(lg,'ItemTokenSize'), lg.ItemTokenSize=[34 12]; end
lg.Units='normalized'; drawnow;
if lg.Position(3)>.92 && cols>2
    lg.NumColumns=ceil(cols/2); drawnow;
end
ax.Position=pos;
p=lg.Position; p(1)=max(.04,(1-p(3))/2); p(2)=.032; lg.Position=p;
end

function y=pb_metric(T,ix,col)
values=T.(col); y=double(values(ix));
if ismember('Status',T.Properties.VariableNames)
    status=string(T.Status(ix));
    y(~ismember(status,["COMPLETED","UNVERIFIED_STATUS"]))=NaN;
end
y(~isfinite(y))=NaN; y=y(:).';
end

function h=pb_compare(ax,T,i0,i5,metric,labels)
x=1:numel(i0); refValues=T.(['Kenyon_' metric]); ref=double(refValues(i0)); ref2=double(refValues(i5)); ref=ref(:).'; ref2=ref2(:).';
assert(all(abs(ref-ref2)<1e-8 | (isnan(ref)&isnan(ref2))),'Published benchmark reference differs across damping rows.');
h=gobjects(1,3); h(1)=line(ax,x-.20,ref,'LineStyle','none','Marker','d','MarkerFaceColor','none','Color',[.12 .12 .12],'MarkerSize',6,'LineWidth',1,'DisplayName','Kenyon (published)');
h(2)=line(ax,x,pb_metric(T,i0,['Model_' metric]),'LineStyle','none','Marker','o','MarkerFaceColor',[0.00 .37 .62],'Color',[0.00 .37 .62],'MarkerSize',6,'DisplayName','Model D_{SG}=0.001');
h(3)=line(ax,x+.20,pb_metric(T,i5,['Model_' metric]),'LineStyle','none','Marker','s','MarkerFaceColor',[.76 .27 .05],'Color',[.76 .27 .05],'MarkerSize',6,'DisplayName','Model D_{SG}=5');
set(ax,'XTick',x,'XTickLabel',labels,'XLim',[.5 numel(x)+.5]);
end

function f=pb_fig(w,h)
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 w h],'Renderer','painters','InvertHardcopy','off');
% Keep exact page dimensions so exported vector and raster artwork retain
% the intentional outer whitespace (exportgraphics auto-crops by default).
set(f,'PaperUnits','centimeters','PaperSize',[w h],'PaperPosition',[0 0 w h],'PaperPositionMode','manual');
end

function ax=pb_panel(f,nrows,r,c)
% Explicit panel margins, inter-column gutter and separate legend band.
% Column positions leave space for the full right-hand y-axis label.
x=[.100 .574]; w=.389;
if nrows==2
    y=[.601 .185]; h=.332;
else
    y=.278; h=.637;
end
ax=axes('Parent',f,'Units','normalized','Position',[x(c) y(r) w h]);
pb_axes(ax);
end

function pb_panel_title(ax,idx,description)
% Keep the bold panel index separate and left-aligned from the title.
title(ax,description,'FontName','Times New Roman','FontSize',10,'FontWeight','normal');
text(ax,0,1.026,['(' idx ')'],'Units','normalized','HorizontalAlignment','left','VerticalAlignment','bottom','FontName','Times New Roman','FontSize',10.5,'FontWeight','bold','Clipping','off');
end

function pb_axes(ax)
set(ax,'FontName','Times New Roman','FontSize',9.5,'LineWidth',.8,'TickDir','out','Box','on','XColor',[.12 .12 .12],'YColor',[.12 .12 .12],'Color','w','Layer','top');
hold(ax,'on'); grid(ax,'on'); ax.XGrid='off'; ax.GridColor=[.88 .88 .88]; ax.GridAlpha=1;
end

function pb_export(f,out,name)
base=fullfile(out,name);
% Refuse accidental replacement of existing output files by using a suffix.
k=1; while any(cellfun(@(e)isfile([base e]),{'.pdf','.png','.svg','.fig'})), base=fullfile(out,sprintf('%s_%02d',name,k)); k=k+1; end
cleanup=onCleanup(@()close(f)); %#ok<NASGU>
drawnow;
print(f,[base '.pdf'],'-dpdf','-painters');
print(f,[base '.png'],'-dpng','-r600');
try, print(f,[base '.svg'],'-dsvg','-painters'); catch ME, warning('PlotBenchmark:SVG','SVG unavailable: %s. Vector PDF saved.',ME.message); end
savefig(f,[base '.fig']);
fprintf('Exported %s\n',base);
end
