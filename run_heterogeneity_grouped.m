function run_heterogeneity_grouped
clc;
format long;
beep off;

%% Settings
n_to_run=Inf;
batch_size=200;
VG0=0.1;
masc=5; % mmol total vitamin C per day
single_times=19.5*60; % 19:30
split_times=[9*60,13*60,19.5*60]; % 09:00, 13:00, 19:30
n_intervals_baseline=100;
n_intervals_supp=1000;

%% Load original population and results
B=load('population_baseline.mat','P','total_NN');
S=load('population_supp_m5_1dose.mat','total_NN_supp');
T=load('population_supp_m5_3third.mat','total_NN_supp');

n_original=numel(B.P);
assert(numel(B.total_NN)==n_original && numel(S.total_NN_supp)==n_original && numel(T.total_NN_supp)==n_original,'Original .mat files have inconsistent population sizes.');
n=min(n_original,n_to_run);
assert(n>=1 && n==floor(n),'n_to_run must select an integer number of individuals.');
Pfull=B.P(1:n);

output_dir=sprintf('heterogeneity_sweep_n%d',n);
if ~exist(output_dir,'dir')
    mkdir(output_dir);
end

%% Parameter groups
% Meal and drinking fluxes vary with body mass
phys_fields={'mass','VP','VSI','VSG','Qc','Rend','qmb','qml','qmd','qdb','qdl','qdd','qd1','kG0','QSG','fret','pSIna','kin'};
exposure_fields={'cEna','cEni','cDna','cDni','cEasc'};
kinetic_fields={'kn0','ka0'};

%% Reference parameters
pRef=Pfull(1);

pRef.mass=75;
pRef.VP=15;
pRef.VSI=0.8;
pRef.VSG=0.02;
pRef.Qc=0.05;
pRef.Rend=7e-4;

% Food and drinking fluxes at 75 kg
pRef.qmb=0.0126;
pRef.qml=0.0129;
pRef.qmd=0.012;
pRef.qdb=pRef.qmb;
pRef.qdl=pRef.qml;
pRef.qdd=pRef.qmd;
pRef.qd1=0.0198;

pRef.kG0=2.5e-2;
pRef.QSG=8.4e-4;
pRef.fret=60/(60+20); % mean of beta(60,20)
pRef.pSIna=1e-1;
pRef.kin=5e-4;

pRef.kn0=5e-1;
pRef.ka0=5e-2;

pRef.cEna=1.5;
pRef.cEni=2.5e-2;
pRef.cDna=2.5e-1;
pRef.cDni=1e-2;
pRef.cEasc=7.5e-1;

% Dosing parameters are set for each simulation
pRef.masc=0;
pRef.tasc=single_times;

%% Populations
case_names={'full','physiology','exposure','kinetics','physiology_exposure'};
case_labels={'Full','Physiology','Exposure','Kinetics','Physiology + exposure'};
vary_by_case={[phys_fields exposure_fields kinetic_fields],phys_fields,exposure_fields,kinetic_fields,[phys_fields exposure_fields]};

results=repmat(struct('name','','label','','vary_fields',{{}},'baseline',[],'single',[],'split',[],'E_single',[],'E_split',[],'B_split',[]),1,numel(case_names));

results(1).name=case_names{1};
results(1).label=case_labels{1};
results(1).vary_fields=vary_by_case{1};
results(1).baseline=B.total_NN(1:n);
results(1).single=S.total_NN_supp(1:n);
results(1).split=T.total_NN_supp(1:n);

%% Restricted parameter-group simulations
for k=2:numel(case_names)
    case_name=case_names{k};
    fprintf('\n=== %s (%d individuals) ===\n',case_name,n);

    % Retain original sampled values for the selected parameter groups
    Pcase=repmat(pRef,1,n);
    varying=vary_by_case{k};

    for i=1:n
        for f=1:numel(varying)
            field=varying{f};
            Pcase(i).(field)=Pfull(i).(field);
        end
    end

    checkpoint_file=fullfile(output_dir,[case_name '.mat']);

    % Load checkpoint if the parameter population is unchanged
    if isfile(checkpoint_file)
        C=load(checkpoint_file,'Pcase','baseline','single','split','done');
        assert(isequaln(C.Pcase,Pcase),'Checkpoint %s has a different input population. Delete it to rerun.',checkpoint_file);
        baseline=C.baseline;
        single=C.single;
        split=C.split;
        done=C.done;
        assert(numel(done)==n && numel(baseline)==n && numel(single)==n && numel(split)==n,'Bad checkpoint length.');
    else
        baseline=nan(n,1);
        single=nan(n,1);
        split=nan(n,1);
        done=false(n,1);
    end

    for first=1:batch_size:n
        batch_ids=first:min(first+batch_size-1,n);
        todo_ids=batch_ids(~done(batch_ids));

        if isempty(todo_ids)
            continue;
        end

        Pbatch=Pcase(todo_ids);
        nb=numel(todo_ids);
        b_out=zeros(nb,1);
        s_out=zeros(nb,1);
        t_out=zeros(nb,1);

        parfor j=1:nb
            p=Pbatch(j);

            % Baseline
            p.masc=0;
            p.tasc=single_times;
            b_out(j)=cumulative_noc(p,VG0,n_intervals_baseline);

            % Single dose
            p.masc=masc;
            p.tasc=single_times;
            s_out(j)=cumulative_noc(p,VG0,n_intervals_supp);

            % Split dose
            p.tasc=split_times;
            t_out(j)=cumulative_noc(p,VG0,n_intervals_supp);
        end

        baseline(todo_ids)=b_out;
        single(todo_ids)=s_out;
        split(todo_ids)=t_out;
        done(todo_ids)=true;

        save(checkpoint_file,'Pcase','baseline','single','split','done','case_name','varying','pRef','-v7.3');
        fprintf('  %d/%d completed; checkpoint saved.\n',sum(done),n);
    end

    assert(all(done),'Population simulation did not complete.');
    results(k).name=case_name;
    results(k).label=case_labels{k};
    results(k).vary_fields=varying;
    results(k).baseline=baseline;
    results(k).single=single;
    results(k).split=split;
end

%% Supplementation response
for k=1:numel(results)
    b=results(k).baseline(:);
    s=results(k).single(:);
    t=results(k).split(:);

    if any(~isfinite(b) | ~isfinite(s) | ~isfinite(t)) || any(b<=0 | s<=0)
        error('Non-finite or non-positive denominators in %s. Inspect outputs; no data have been dropped.',results(k).name);
    end

    results(k).E_single=100*(1-s./b);
    results(k).E_split=100*(1-t./b);
    results(k).B_split=100*(1-t./s);
end

%% Save results and summary statistics
settings=struct('n',n,'VG0',VG0,'masc',masc,...
    'single_times',single_times,'split_times',split_times,...
    'n_intervals_baseline',n_intervals_baseline,'n_intervals_supp',n_intervals_supp,...
    'phys_fields',{phys_fields},'exposure_fields',{exposure_fields},'kinetic_fields',{kinetic_fields},'reference',pRef);

save(fullfile(output_dir,'grouped_heterogeneity_results.mat'),'results','settings','case_names','case_labels','-v7.3');

all_rows=table();
summary_rows=table();

for k=1:numel(results)
    r=results(k);

    tab=table(repmat(string(r.name),n,1),(1:n)',...
        r.baseline(:),r.single(:),r.split(:),r.E_single(:),r.E_split(:),r.B_split(:),...
        'VariableNames',{'Scenario','Individual','NOC_baseline','NOC_single','NOC_split','E_single_pct','E_split_pct','B_split_pct'});

    all_rows=[all_rows;tab]; %#ok<AGROW>

    es=summary_stats(r.E_single);
    bs=summary_stats(r.B_split);

    row=table(string(r.name),es.mean,es.median,es.sd,es.iqr,es.p5,es.p95,...
        bs.mean,bs.median,bs.sd,bs.iqr,bs.p5,bs.p95,...
        'VariableNames',{'Scenario','E_mean','E_median','E_SD','E_IQR','E_p5','E_p95','B_mean','B_median','B_SD','B_IQR','B_p5','B_p95'});

    summary_rows=[summary_rows;row]; %#ok<AGROW>
end

writetable(all_rows,fullfile(output_dir,'grouped_heterogeneity_individuals.csv'));
writetable(summary_rows,fullfile(output_dir,'grouped_heterogeneity_summary.csv'));
disp(summary_rows);

%% Figure
E=zeros(n,numel(results));
B=zeros(n,numel(results));

for k=1:numel(results)
    E(:,k)=results(k).E_single;
    B(:,k)=results(k).B_split;
end

fig=figure('Color','w','Position',[100 80 1350 780]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

% Panel (a)
nexttile;
boxplot(E,'Labels',case_labels);
ylabel('Single-dose efficacy, $E_{\%}$ (\%)','Interpreter','latex','FontSize',20);
set(gca,'FontSize',16);
box on;
text(0.98,0.93,'(a)','Units','normalized','HorizontalAlignment','right','Interpreter','latex','FontSize',22);

% Panel (b)
nexttile;
boxplot(B,'Labels',case_labels);
ylabel('Split-dose benefit, $B_{\%}$ (\%)','Interpreter','latex','FontSize',20);
set(gca,'FontSize',16);
box on;
text(0.98,0.93,'(b)','Units','normalized','HorizontalAlignment','right','Interpreter','latex','FontSize',22);

savefig(fig,fullfile(output_dir,'grouped_heterogeneity_comparison.fig'));
exportgraphics(fig,fullfile(output_dir,'grouped_heterogeneity_comparison.png'),'Resolution',300);

fprintf('\nFinished. All results saved in: %s\n',output_dir);
end

function total=cumulative_noc(p,VG0,n_intervals)
% Integrate over 48 h and calculate cumulative NOC formation on day 2

dt=2880/n_intervals;
y0=[VG0,0,0,0,0,0,0,0,0,0];
opts=odeset('Mass',@(t,y) mass_matrix(t,y,p.VSI,p.VP,p.VSG),'RelTol',1e-6,'AbsTol',1e-9);
total=0;

for j=0:n_intervals-1
    tspan=[j*dt,(j+1)*dt];

    [tsol,ysol]=ode15s(@(t,y) nitrate_differential_equations(t,y,p.kG0,p.cEna,p.QSG,p.fret,p.pSIna,p.Qc,p.kn0,...
        p.VSI,p.VP,p.cEni,p.cDna,p.cDni,p.cEam,p.cDam,p.cEasc,p.cDasc,p.ka0,p.tmbs,p.tmbe,p.tmls,p.tmle,p.tmds,p.tmde,...
        p.qmb,p.qml,p.qmd,p.qdb,p.qdl,p.qdd,p.tasc,p.masc,p.td1s,p.td1e,p.td2s,p.td2e,p.td3s,p.td3e,p.qd1,p.Rend,...
        p.VGlp,p.VGup,p.kG_left_min,p.kG_right_min,p.steep_left,p.steep_right,p.Vdecays,p.Vdecaye,p.tau,p.steep,p.kin,p.VSG),tspan,y0,opts);

    if j>=n_intervals/2
        VG=ysol(:,1);
        transition=0.5*(1+tanh(p.steep*(VG-p.Vdecays)));
        kn=p.kn0.*exp(-transition.*(VG-p.Vdecays)/p.tau);
        rate=kn.*VG.*ysol(:,3).*ysol(:,4);
        total=total+trapz(tsol,rate);
    end

    y0=ysol(end,:);
end
end

function s=summary_stats(x)
x=x(:);
q=prctile(x,[5 95]);
s=struct('mean',mean(x),'median',median(x),'sd',std(x),'iqr',iqr(x),'p5',q(1),'p95',q(2));
end