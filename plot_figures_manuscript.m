function plot_figures_manuscript
clc;
clear;
close all;
format long;
beep off;

%% Load baseline population
load('population_baseline.mat','P','time_points','mGnn_all','mGnn_total','total_NN');

baseline_total=total_NN;
mass=[P.mass]';

%% Load supplementation data

dose_names={'1dose','3third'};

single_1=load('population_supp_m1_1dose.mat');
single_5=load('population_supp_m5_1dose.mat');

split_1=load('population_supp_m1_3third.mat');
split_5=load('population_supp_m5_3third.mat');

figure('Color','w','Position',[100 50 1400 750])

tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

time_hours=time_points/60;

%% figure 1 -- effect of vitamin C on nitrosation

% panel(a)
nexttile(1);
baseline_rate=mGnn_all./repmat(mass,1,size(mGnn_all,2));
supp_rate=single_5.mGnn_all_supp./repmat(mass,1,size(mGnn_all,2));

p5_base=prctile(baseline_rate,5,1);
p95_base=prctile(baseline_rate,95,1);
p50_base=prctile(baseline_rate,50,1);

p5_supp=prctile(supp_rate,5,1);
p95_supp=prctile(supp_rate,95,1);
p50_supp=prctile(supp_rate,50,1);

hold on

fill([time_hours fliplr(time_hours)],[p95_base fliplr(p5_base)],[0.7 0.7 0.7],'EdgeColor','none','FaceAlpha',0.35);

fill([time_hours fliplr(time_hours)],[p95_supp fliplr(p5_supp)],[0.3 0.3 1],'EdgeColor','none','FaceAlpha',0.25);

plot(time_hours,p50_base,'k','LineWidth',2.5)
plot(time_hours,p50_supp,'b','LineWidth',2.5)

xlim([0 24])
xticks(0:6:24)
xticklabels({'0:00','6:00','12:00','18:00','24:00'})

set(gca,'FontSize',18)

xlabel('Time of day','Interpreter','latex','FontSize',20)
ylabel('$\kappa^{(G)}_{NOC}(t)/m$','Interpreter','latex','FontSize',20)

xline(8,'k--','LineWidth',1.5)
xline(12,'k--','LineWidth',1.5)
xline(18,'k--','LineWidth',1.5)
text(0.08,0.915,'(a)','Units','normalized','HorizontalAlignment','right','FontSize',22,'Interpreter','Latex')
box on

% panel (b)

nexttile(2);

baseline_cum=mGnn_total./repmat(mass,1,size(mGnn_total,2));
supp_cum=single_5.mGnn_total_supp./repmat(mass,1,size(mGnn_total,2));

p5_base=prctile(baseline_cum,5,1);
p95_base=prctile(baseline_cum,95,1);
p50_base=prctile(baseline_cum,50,1);

p5_supp=prctile(supp_cum,5,1);
p95_supp=prctile(supp_cum,95,1);
p50_supp=prctile(supp_cum,50,1);

hold on

fill([time_hours fliplr(time_hours)],[p95_base fliplr(p5_base)],[0.7 0.7 0.7],'EdgeColor','none','FaceAlpha',0.3);

fill([time_hours fliplr(time_hours)],[p95_supp fliplr(p5_supp)],[0.3 0.3 1],'EdgeColor','none','FaceAlpha',0.25);

plot(time_hours,p50_base,'k','LineWidth',2)
plot(time_hours,p50_supp,'b','LineWidth',2)

xlim([0 24])
xticks(0:6:24)
xticklabels({'0:00','6:00','12:00','18:00','24:00'})
set(gca,'FontSize',18)
xlabel('Time of day','Interpreter','latex','FontSize',20)
ylabel('$\Sigma_{NOC}(t)/m$','Interpreter','latex','FontSize',20)

text(0.08,0.915,'(b)','Units','normalized','HorizontalAlignment','right','FontSize',22,'Interpreter','Latex')

box on

% panel (c)

nexttile([1 2]);

all_data=[];
groups=[];

for m=[0:5,10]
    filename=sprintf('population_supp_m%d_1dose.mat',m);
    D=load(filename,'total_NN_supp');

    all_data=[all_data; D.total_NN_supp./mass];
    groups=[groups; m*ones(size(D.total_NN_supp,1),1)];
end

boxplot(all_data,groups,'Widths',0.65)
set(gca,'FontSize',18)
xlabel('$m_{vC}$ (mmol)','Interpreter','latex','Fontsize',20)
ylabel('$\Sigma(m_{vC},\mathbf{\tau}_{1})/m$ (mmol kg$^{-1}$)','Interpreter','latex','Fontsize',20)

text(0.04,0.915,'(c)','Units','normalized','HorizontalAlignment','right','FontSize',22,'Interpreter','Latex')



% statistics
doses=[1 5 10];
fprintf('SUPPLEMENTATION SUMMARY STATISTICS\n');
for d=doses

    S=load(sprintf('population_supp_m%d_1dose.mat', d), 'total_NN_supp');

    baseline_end=baseline_total(:,end);
    supp_end=S.total_NN_supp(:,end);

    reduction=100*(baseline_end-supp_end)./baseline_end;

    % stats
    med_r=median(reduction);
    mean_r=mean(reduction);
    iqr_r=iqr(reduction);

    p5=prctile(reduction,5);
    p95=prctile(reduction,95);

    fprintf('\n%d mmol vitamin C:\n', d);
    fprintf('Median reduction=%.2f %%\n', med_r);
    fprintf('Mean reduction=%.2f %%\n', mean_r);
    fprintf('IQR=%.2f %%\n', iqr_r);
    fprintf('5–95%% range=[%.2f, %.2f] %%\n', p5, p95);

end

%% fig.2 (Dose splitting + distributions)
figure('Color','w','Position',[100 100 1600 700])

tiledlayout(2,3,'Padding','compact','TileSpacing','compact');

panel_letters={'(a)','(b)','(c)','(d)','(e)','(f)'};


baseline_total=baseline_total(:);

single1_total=single_1.total_NN_supp(:);
single5_total=single_5.total_NN_supp(:);

split1_total=split_1.total_NN_supp(:);
split5_total=split_5.total_NN_supp(:);

mass=mass(:);

baseline_perkg=baseline_total./mass;

single1_perkg=single1_total./mass;
single5_perkg=single5_total./mass;

split1_perkg=split1_total./mass;
split5_perkg=split5_total./mass;

single_all={single1_perkg, single5_perkg};
split_all={split1_perkg, split5_perkg};

dose_label=["1 mmol","5 mmol"];

stats=struct();

for row=1:2

    baseline_plot=baseline_perkg;
    single_plot=single_all{row};
    split_plot=split_all{row};

    ax1=nexttile((row-1)*3 + 1);
    hold on

    histogram(baseline_plot,50,'Normalization','pdf','FaceColor',[0.5 0.5 0.5],'FaceAlpha',0.4)
    histogram(single_plot,50,'Normalization','pdf','FaceColor',[0.2 0.4 0.9],'FaceAlpha',0.35)
    histogram(split_plot,50,'Normalization','pdf','FaceColor',[0.2 0.7 0.3],'FaceAlpha',0.35)

    [f0,xi0]=ksdensity(baseline_plot,'Support','positive');
    [f1,xi1]=ksdensity(single_plot,'Support','positive');
    [f2,xi2]=ksdensity(split_plot,'Support','positive');

    plot(xi0,f0,'k','LineWidth',2)
    plot(xi1,f1,'Color',[0.2 0.4 0.9],'LineWidth',2)
    plot(xi2,f2,'Color',[0.2 0.7 0.3],'LineWidth',2)

    set(gca,'FontSize',18)
    box on

    ylabel('Probability density','Interpreter','latex','FontSize',20)
    legend('Baseline','Single','Split','Interpreter','latex','Location','east','Fontsize',14)

    text(0.95,0.92,panel_letters{(row-1)*3 + 1},'Units','normalized','HorizontalAlignment','right','FontSize',24,'Interpreter','latex')

    xticks(0:1e-4:4e-4)
    xticklabels({'0','0.0001','0.0002','0.0003','0.0004'})
    xlim([0 4e-4])

    if row == 2
        xlabel('$\Sigma(m_{vC},\mathbf{\tau})/m$ (mmol kg$^{-1}$)','Interpreter','latex','FontSize',20)
    end

    nexttile((row-1)*3 + 2)
    hold on

    pct_single=100*(baseline_plot-single_plot)./baseline_plot;
    pct_single=pct_single(isfinite(pct_single));

    pct_split=100*(baseline_plot-split_plot)./baseline_plot;
    pct_split=pct_split(isfinite(pct_split));

    histogram(pct_single,25,'Normalization','pdf','FaceColor',[0.3 0.3 0.3],'FaceAlpha',0.5);
    histogram(pct_split,50,'Normalization','pdf','FaceColor',[0.85 0.3 0.3],'FaceAlpha',0.5);

    set(gca,'FontSize',18)
    box on

    legend('Single dose','Split dose','Location','east','Interpreter','Latex','Fontsize',14)

    text(0.95,0.92,panel_letters{(row-1)*3 + 2},'Units','normalized','HorizontalAlignment','right','FontSize',24,'Interpreter','latex')

    if row==2
        xlabel('\% reduction vs baseline','Interpreter','latex','FontSize',20)
    end

    nexttile((row-1)*3+3)

    pct_split_gain=100*(single_plot - split_plot)./single_plot;
    pct_split_gain=pct_split_gain(isfinite(pct_split_gain));

    histogram(pct_split_gain,50,'FaceColor',[0.2 0.5 0.9],'FaceAlpha',0.7)

    set(gca,'FontSize',18)
    box on

    text(0.95,0.92,panel_letters{(row-1)*3 + 3},'Units','normalized','HorizontalAlignment','right','FontSize',24,'Interpreter','latex')

    if row==2
        xlabel('\% additional reduction from splitting','Interpreter','latex','FontSize',20)
    end
    
    
    % stats
    q5_single=prctile(pct_single,5);
    q95_single=prctile(pct_single,95);

    q5_split=prctile(pct_split,5);
    q95_split=prctile(pct_split,95);

    stats(row).dose=dose_label(row);

    stats(row).single.mean=mean(pct_single);
    stats(row).single.median=median(pct_single);
    stats(row).single.IQR=iqr(pct_single);
    stats(row).single.q5=q5_single;
    stats(row).single.q95=q95_single;
    
    stats(row).split.mean=mean(pct_split);
    stats(row).split.median=median(pct_split);
    stats(row).split.IQR=iqr(pct_split);
    stats(row).split.q5=q5_split;
    stats(row).split.q95=q95_split;
    
    q5_gain=prctile(pct_split_gain,5);
    q95_gain=prctile(pct_split_gain,95);
    
    stats(row).split_gain.mean=mean(pct_split_gain);
    stats(row).split_gain.median=median(pct_split_gain);
    stats(row).split_gain.IQR=iqr(pct_split_gain);
    stats(row).split_gain.q5=q5_gain;
    stats(row).split_gain.q95=q95_gain;
    
    abs_single=single_plot;
    abs_split=split_plot;
    abs_base=baseline_plot;
    
    stats(row).absolute.baseline.mean=mean(abs_base);
    stats(row).absolute.baseline.median=median(abs_base);
    stats(row).absolute.baseline.IQR=iqr(abs_base);
    stats(row).absolute.baseline.q5=prctile(abs_base,5);
    stats(row).absolute.baseline.q95=prctile(abs_base,95);
    
    stats(row).absolute.single.mean=mean(abs_single);
    stats(row).absolute.single.median=median(abs_single);
    stats(row).absolute.single.IQR=iqr(abs_single);
    stats(row).absolute.single.q5=prctile(abs_single,5);
    stats(row).absolute.single.q95=prctile(abs_single,95);
    
    stats(row).absolute.split.mean=mean(abs_split);
    stats(row).absolute.split.median=median(abs_split);
    stats(row).absolute.split.IQR=iqr(abs_split);
    stats(row).absolute.split.q5=prctile(abs_split,5);
    stats(row).absolute.split.q95=prctile(abs_split,95);
    
end

for i=1:numel(stats)
    fprintf('Dose: %s\n', stats(i).dose);

    fprintf('\nSingle dose:\n');
    fprintf('Mean=%.2f\n', stats(i).single.mean);
    fprintf('Median=%.2f\n', stats(i).single.median);
    fprintf('IQR=%.2f\n', stats(i).single.IQR);
    fprintf('5–95 =[%.2f, %.2f]\n', stats(i).single.q5, stats(i).single.q95);

    fprintf('\nSplit dose:\n');
    fprintf('Mean=%.2f\n', stats(i).split.mean);
    fprintf('Median=%.2f\n', stats(i).split.median);
    fprintf('IQR=%.2f\n', stats(i).split.IQR);
    fprintf('5–95=[%.2f, %.2f]\n', stats(i).split.q5, stats(i).split.q95);

    fprintf('\nABSOLUTE NOC BURDEN:\n');

    fprintf('\nBaseline:\n');
    fprintf('Mean=%.5e\n', stats(i).absolute.baseline.mean);
    fprintf('Median=%.5e\n', stats(i).absolute.baseline.median);
    fprintf('IQR=%.5e\n', stats(i).absolute.baseline.IQR);
    fprintf('5–95=[%.5e, %.5e]\n', stats(i).absolute.baseline.q5, stats(i).absolute.baseline.q95);
    
    fprintf('\nSingle dose:\n');
    fprintf('Mean=%.5e\n', stats(i).absolute.single.mean);
    fprintf('Median=%.5e\n', stats(i).absolute.single.median);
    fprintf('IQR=%.5e\n', stats(i).absolute.single.IQR);
    fprintf('5–95=[%.5e, %.5e]\n', stats(i).absolute.single.q5, stats(i).absolute.single.q95);
    
    fprintf('\nSplit dose:\n');
    fprintf('Mean=%.5e\n', stats(i).absolute.split.mean);
    fprintf('Median=%.5e\n', stats(i).absolute.split.median);
    fprintf('IQR=%.5e\n', stats(i).absolute.split.IQR);
    fprintf('5–95=[%.5e, %.5e]\n', stats(i).absolute.split.q5, stats(i).absolute.split.q95);
    
    fprintf('\nAdditional benefit from dose splitting:\n');
    fprintf('Mean=%.2f\n', stats(i).split_gain.mean);
    fprintf('Median=%.2f\n', stats(i).split_gain.median);
    fprintf('IQR=%.2f\n', stats(i).split_gain.IQR);
    fprintf('5–95=[%.2f, %.2f]\n', stats(i).split_gain.q5, stats(i).split_gain.q95);
end

%% fig. 5 PRCC analysis (supp. and split dose)

rng(1)

fields={'kG0','QSG','fret','VSG','kin','pSIna','kn0','VSI','VP','ka0','Qc','cEasc','cEna','cEni','cDna','cDni','Rend'};

param_names={'$K_G$','$Q_{SG}$','$f_R$','$V_{SG}$','$k_{SG}$','$p_{NO_{3}}^{(SI)}$','$K_n$','$V_{SI}$','$V_P$','$K_a$','$Q_c$','$c_{vC}^{(E)}$',...
               '$c_{NO_3}^{(E)}$','$c_{NO_2}^{(E)}$','$c_{NO_3}^{(D)}$','$c_{NO_2}^{(D)}$','$\sigma_{NO_3}^{(P)}$'};

n_params=numel(fields);
n=numel(P);

X=zeros(n, n_params);
for j=1:n_params
    X(:,j)=[P.(fields{j})]';
end

Y1=100*(baseline_total-single_5.total_NN_supp)./baseline_total;
Y2=100*(single_5.total_NN_supp-split_5.total_NN_supp)./single_5.total_NN_supp;

Xr=tiedrank(X);
Y1r=tiedrank(Y1);
Y2r=tiedrank(Y2);

local_prcc=@(Xr,Yr,i) corr(Xr(:,i) - [ones(n,1) Xr(:,setdiff(1:n_params,i))]*([ones(n,1) Xr(:,setdiff(1:n_params,i))]\Xr(:,i)), ...
    Yr-[ones(n,1) Xr(:,setdiff(1:n_params,i))] *([ones(n,1) Xr(:,setdiff(1:n_params,i))]\Yr));

n_boot=1000;

PRCC1=zeros(n_params,1);
PRCC2=zeros(n_params,1);

PRCC1_boot=zeros(n_boot,n_params);
PRCC2_boot=zeros(n_boot,n_params);

for i=1:n_params
    PRCC1(i)=local_prcc(Xr,Y1r,i);
    PRCC2(i)=local_prcc(Xr,Y2r,i);
end

for b=1:n_boot
    idx=randsample(n,n,true);

    Xb=X(idx,:);
    Y1b=Y1(idx);
    Y2b=Y2(idx);

    Xrb=tiedrank(Xb);
    Y1rb=tiedrank(Y1b);
    Y2rb=tiedrank(Y2b);

    for i=1:n_params
        PRCC1_boot(b,i)=local_prcc(Xrb, Y1rb, i);
        PRCC2_boot(b,i)=local_prcc(Xrb, Y2rb, i);
    end
end

CI1_low=prctile(PRCC1_boot,2.5)';
CI1_high=prctile(PRCC1_boot,97.5)';

CI2_low=prctile(PRCC2_boot,2.5)';
CI2_high=prctile(PRCC2_boot,97.5)';

env_terms={'$c_{vC}^{(E)}$','$c_{NO_3}^{(E)}$','$c_{NO_2}^{(E)}$','$c_{NO_3}^{(D)}$','$c_{NO_2}^{(D)}$'};

env_mask=ismember(param_names, env_terms);

[~, idx1]=sort(abs(PRCC1),'descend');
[~, idx2]=sort(abs(PRCC2),'descend');

PRCC1_plot=PRCC1(idx1);
CI1_low_plot=CI1_low(idx1);
CI1_high_plot=CI1_high(idx1);
names1=param_names(idx1);
env_mask1=env_mask(idx1);

PRCC2_plot=PRCC2(idx2);
CI2_low_plot=CI2_low(idx2);
CI2_high_plot=CI2_high(idx2);
names2=param_names(idx2);
env_mask2=env_mask(idx2);

figure('Color','w','Position',[100 50 1400 700])
tiledlayout(2,1,'Padding','compact','TileSpacing','compact')

%% panel (a)
ax1=nexttile;
hold on

for i=1:n_params
    if env_mask1(i)
        c=[0.85 0.35 0.75];
    else
        c=[0.1 0.2 0.6];
    end

    bar(i,PRCC1_plot(i),'FaceColor',c,'EdgeColor','k')

    errorbar(i,PRCC1_plot(i),PRCC1_plot(i)-CI1_low_plot(i),CI1_high_plot(i)-PRCC1_plot(i),'k','LineWidth',1.2)
end

yline(0,'k--','LineWidth',1.2)

xticks(1:n_params)
xticklabels(names1)
xtickangle(45)

set(gca,'FontSize',18,'TickLabelInterpreter','latex')
box on

ylabel('PRCC','Interpreter','latex','Fontsize',20)

text(0.98,0.925,'(a)','Units','normalized','HorizontalAlignment','right','FontSize',24,'Interpreter','latex')

text(0.98,0.125,'Single dose','Units','normalized','HorizontalAlignment','right','FontSize',20,'Interpreter','latex')

%% panel (b)
ax2=nexttile;
hold on

for i=1:n_params
    if env_mask2(i)
        c=[0.85 0.35 0.75];
    else
        c=[0.1 0.2 0.6];
    end

    bar(i,PRCC2_plot(i),'FaceColor',c,'EdgeColor','k')

    errorbar(i,PRCC2_plot(i),PRCC2_plot(i)-CI2_low_plot(i),CI2_high_plot(i)-PRCC2_plot(i),'k','LineWidth',1.2)
end

yline(0,'k--','LineWidth',1.2)
xticks(1:n_params)
xticklabels(names2)
xtickangle(45)
set(gca,'FontSize',18,'TickLabelInterpreter','latex')
box on
ylabel('PRCC','Interpreter','latex','Fontsize',20)
xlabel('Parameter','Interpreter','latex','Fontsize',20)
text(0.98,0.925,'(b)','Units','normalized','HorizontalAlignment','right','FontSize',24,'Interpreter','latex')
text(0.98,0.125,'Split-dose advantage','Units','normalized','HorizontalAlignment','right','FontSize',20,'Interpreter','latex')

% stats
fprintf('FULL PRCC RESULTS (ALL PARAMETERS)\n');

for i=1:n_params
    fprintf('\nParameter: %s\n', param_names{i});

    fprintf('SINGLE DOSE (effect on reduction)\n');
    fprintf('PRCC=%.4f\n', PRCC1(i));
    fprintf('95%% CI=[%.4f, %.4f]\n', CI1_low(i), CI1_high(i));

    fprintf('SPLIT-DOSE ADVANTAGE\n');
    fprintf('PRCC=%.4f\n', PRCC2(i));
    fprintf('95%% CI=[%.4f, %.4f]\n', CI2_low(i), CI2_high(i));
end


%% fig. 3 mechanistic phenotype analysis

baseline=baseline_total(:);
single=single_5.total_NN_supp(:);
split=split_5.total_NN_supp(:);

Y_single=100*(baseline-single)./baseline;
Y_split=100*(single-split)./single;

% Single-dose response groups
q25_single=prctile(Y_single,25);
q75_single=prctile(Y_single,75);
single_low=Y_single<=q25_single;
single_high=Y_single>=q75_single;
single_mid=~(single_low | single_high);
% Split-dose advantage groups
q25_split=prctile(Y_split,25);
q75_split=prctile(Y_split,75);
split_low=Y_split<=q25_split;
split_high=Y_split>=q75_split;
split_mid=~(split_low | split_high);

fields={'kG0','QSG','fret','VSG','kin','pSIna','kn0','VSI','VP','ka0','Qc','cEasc','cEna','cEni','cDna','cDni','Rend'};

param_names={'$K_G$','$Q_{SG}$','$f_R$','$V_{SG}$','$k_{SG}$','$p_{NO_3}^{(SI)}$', '$K_n$','$V_{SI}$','$V_P$','$K_a$','$Q_c$','$c_{vC}^{(E)}$',...
             '$c_{NO_3}^{(E)}$','$c_{NO_2}^{(E)}$','$c_{NO_3}^{(D)}$','$c_{NO_2}^{(D)}$','$\sigma_{NO_3}^{(P)}$'};

n=numel(P);
X=zeros(n,length(fields));

for i=1:length(fields)
    X(:,i)=[P.(fields{i})]';
end

% Standardise parameters
Xz=(X-mean(X))./std(X);

%% Calculate phenotype signatures

single_signature=zeros(length(fields),3);
split_signature=zeros(length(fields),3);

for i=1:length(fields)
    % Single-dose response
    single_signature(i,1)=mean(Xz(single_low,i));
    single_signature(i,2)=mean(Xz(single_mid,i));
    single_signature(i,3)=mean(Xz(single_high,i));

    % Split-dose advantage
    split_signature(i,1)=mean(Xz(split_low,i));
    split_signature(i,2)=mean(Xz(split_mid,i));
    split_signature(i,3)=mean(Xz(split_high,i));
end

%% High vs low phenotype separation

single_effect=zeros(length(fields),1);
split_effect=zeros(length(fields),1);

for i=1:length(fields)
    single_effect(i)=mean(Xz(single_high,i))-mean(Xz(single_low,i));
    split_effect(i)=mean(Xz(split_high,i))-mean(Xz(split_low,i));
end

phenotype_map=[single_effect split_effect];

%% Figure

figure('Color','w','Position',[100 50 1700 700])
tiledlayout(4,6,'Padding','compact','TileSpacing','compact')

% Panel (a): Single-dose phenotype
nexttile([3 3])
barh(single_signature)

yticks(1:length(fields))
yticklabels(param_names)
xlabel('Standardised parameter value','FontSize',20,'Interpreter','Latex')
legend({'Low','Medium','High'},'Fontsize',14,'Location','best')

ax=gca;
ax.TickLabelInterpreter='latex';
ax.XAxis.FontSize=20;
ax.YAxis.FontSize=14;
box on

text(0.97,0.95,'(a)','Interpreter','Latex','Units','normalized','HorizontalAlignment','right','FontSize',24)
text(0.97,0.15,{'Single-dose','responder','phenotype'},'Interpreter','latex','Units','normalized','HorizontalAlignment','right','FontSize',18)

% Panel (b): Split-dose phenotype
nexttile([3 3])
barh(split_signature)

yticks(1:length(fields))
yticklabels(param_names)
xlabel('Standardised parameter value','FontSize',20,'Interpreter','Latex')
legend({'Low','Medium','High'},'Fontsize',14,'Location','southwest')

ax=gca;
ax.TickLabelInterpreter='latex';
ax.XAxis.FontSize=20;
ax.YAxis.FontSize=14;
box on

text(0.97,0.95,'(b)','Interpreter','Latex','Units','normalized','HorizontalAlignment','right','FontSize',24)
text(0.97,0.15,{'Split-dose','advantage','phenotype'},'Interpreter','latex','Units','normalized','HorizontalAlignment','right','FontSize',18)

% Panel (c): Phenotype comparison heatmap
nexttile([1 6])
imagesc(phenotype_map')

lim=max(abs(phenotype_map(:)));
caxis([-lim lim])

% Pastel jet colormap
cmap=jet(256);
cmap=0.5*cmap+0.5;
colormap(gca,cmap)

cb=colorbar;
cb.FontSize=16;
cb.TickLabelInterpreter='latex';

yticks([1 2])
yticklabels({'Single-dose','Split-dose'})
ytickangle(30)

xticks(1:length(fields))
xticklabels(param_names)
xlabel('Parameter','FontSize',20,'Interpreter','Latex')

ax=gca;
ax.TickLabelInterpreter='latex';
ax.XAxis.FontSize=20;
ax.YAxis.FontSize=18;
box on

text(0.98,0.76,'(c)','Interpreter','Latex','Units','normalized','HorizontalAlignment','right','FontSize',24)

%% Output

fprintf('PHENOTYPE SIGNATURE RESULTS\n')
fprintf('\nParameter | Single-dose | Split-dose\n')

for i=1:length(fields)
    fprintf('%s : %.3f %.3f\n',param_names{i},single_effect(i),split_effect(i))
end

fprintf('\nSplit-dose advantage statistics:\n')
fprintf('Median=%.3f %%\n',median(Y_split))
fprintf('5-95%%=[%.3f %.3f] %%\n',prctile(Y_split,5),prctile(Y_split,95))

%% Detailed phenotype characteristics

fprintf('DETAILED PHENOTYPE CHARACTERISTICS\n')

% Single-dose high vs low responders
fprintf('\nSingle-dose response: High vs Low responders\n')
[~,order_single]=sort(abs(single_effect),'descend');

for j=1:length(order_single)
    i=order_single(j);
    fprintf('%s\n',param_names{i})
    fprintf('Low=%.3f\n',mean(Xz(single_low,i)))
    fprintf('High=%.3f\n',mean(Xz(single_high,i)))
    fprintf('Difference=%.3f\n\n',single_effect(i))
end

fprintf('\nSplit-dose advantage: High vs Low responders\n')
fprintf('---------------------------------------------\n')

[~,order_split]=sort(abs(split_effect),'descend');

for j=1:length(order_split)
    i=order_split(j);
    fprintf('%s\n',param_names{i})
    fprintf('Low=%.3f\n',mean(Xz(split_low,i)))
    fprintf('High=%.3f\n',mean(Xz(split_high,i)))
    fprintf('Difference=%.3f\n\n',split_effect(i))
end

%% Compare shared and unique phenotype determinants

fprintf('\nShared phenotype determinants\n')
for i=1:length(fields)
    if sign(single_effect(i))==sign(split_effect(i))
        fprintf('%s: same direction\n',param_names{i})
    end
end

fprintf('\nOpposing phenotype determinants\n')
for i=1:length(fields)
    if sign(single_effect(i))~=sign(split_effect(i))
        fprintf('%s: opposite direction\n',param_names{i})
    end
end

end





