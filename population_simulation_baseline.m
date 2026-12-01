function population_simulation_baseline
clc;
clear; 
close all; 
format long; 
beep off;

%% Settings
n_individuals=10000;
time_points=linspace(0,1440,300); % second day only
VG0=0.1; % initial gastric volume

mGnn_all=zeros(n_individuals,length(time_points));
mGnn_total=zeros(n_individuals,length(time_points));
total_NN=zeros(n_individuals,1);
food_NO3_total=zeros(n_individuals,1);
food_NO2_total=zeros(n_individuals,1);
water_NO3_total=zeros(n_individuals,1);
water_NO2_total=zeros(n_individuals,1);
NO3_total=zeros(n_individuals,1);
NO2_total=zeros(n_individuals,1);
vC_total=zeros(n_individuals,1);

tstart=0;
tend=2*1440;
tspan_total=tend-tstart;
n_intervals=1000;
dt=tspan_total/n_intervals;

P(n_individuals)=struct();

%% population
parfor i=1:n_individuals
    
    p=sample_parameters();
    while ~plausibility_check(p)
        p=sample_parameters();
    end

    P(i)=p;
    
    dt_mb=p.tmbe-p.tmbs;
    dt_ml=p.tmle-p.tmls;
    dt_md=p.tmde-p.tmds;
    
    dt_d1=p.td1e-p.td1s;
    dt_d2=p.td2e-p.td2s;
    dt_d3=p.td3e-p.td3s;
    
    food_NO3=p.cEna*p.qmb*dt_mb+p.cEna*p.qml*dt_ml+p.cEna*p.qmd*dt_md;
    food_NO2=p.cEni*p.qmb*dt_mb+p.cEni*p.qml*dt_ml+p.cEni*p.qmd*dt_md;
        
    water_NO3=p.cDna*p.qdb*dt_mb+p.cDna*p.qdl*dt_ml+p.cDna*p.qdd*dt_md+p.cDna*p.qd1*dt_d1+p.cDna*p.qd1*dt_d2+p.cDna*p.qd1*dt_d3;
    water_NO2=p.cDni*p.qdb*dt_mb+p.cDni*p.qdl*dt_ml+p.cDni*p.qdd*dt_md+p.cDni*p.qd1*dt_d1+p.cDni*p.qd1*dt_d2+p.cDni*p.qd1*dt_d3;
    
    food_NO3_total(i)=food_NO3;
    food_NO2_total(i)=food_NO2;
    
    water_NO3_total(i)=water_NO3;
    water_NO2_total(i)=water_NO2;
    
    NO3_total(i)=food_NO3+water_NO3;
    NO2_total(i)=food_NO2+water_NO2;
    vC_total(i)=p.cEasc*p.qmb*dt_mb+p.cEasc*p.qml*dt_ml+p.cEasc*p.qmd*dt_md;
    
    y0=[VG0,0,0,0,0,0,0,0,0,0];
    
    t=[];
    y=[];
    
    opts=odeset('Mass',@(t,y) mass_matrix(t,y,p.VSI,p.VP,p.VSG),'RelTol',1e-6,'AbsTol',1e-9);
    
    for j=0:n_intervals-1
        tspan=[j*dt,(j+1)*dt];
        [tsol,ysol]=ode15s(@(t,y) nitrate_differential_equations(t,y,p.kG0,p.cEna,p.QSG,p.fret,p.pSIna,p.Qc,p.kn0,...
        p.VSI,p.VP,p.cEni,p.cDna,p.cDni,p.cEam,p.cDam,p.cEasc,p.cDasc,p.ka0,p.tmbs,p.tmbe,p.tmls,p.tmle,p.tmds,p.tmde,p.qmb,p.qml,p.qmd,p.qdb,p.qdl,p.qdd,...
        p.tasc,p.masc,p.td1s,p.td1e,p.td2s,p.td2e,p.td3s,p.td3e,p.qd1,p.Rend,p.VGlp,p.VGup,p.kG_left_min,p.kG_right_min,p.steep_left,p.steep_right,...
        p.Vdecays,p.Vdecaye,p.tau,p.steep,p.kin,p.VSG),tspan,y0,opts);
    
        if j==0
            t=tsol;
            y=ysol;
        else
            t=[t; tsol(2:end)];
            y=[y; ysol(2:end,:)];
        end       
        y0=ysol(end,:);
    end
    
    t=t(:);
    
    kn_all=zeros(size(t));
    for k=1:numel(t)
        VG=y(k,1); 
        transition=0.5*(1+tanh(p.steep*(VG-p.Vdecays)));
        kn_all(k)=p.kn0.*exp(-transition.*(VG-p.Vdecays)/p.tau);
    end
    
    %% remove spin-up
    idx=t>=1440; % keep only post-spin-up
    t_plot=t(idx);
    y_plot=y(idx,:);
    t_rel=t_plot-1440; % shift to 0-based after spin-up
    kn_all_plot=kn_all(idx);
    
    rate=kn_all_plot(:).*y_plot(:,1).*y_plot(:,3).*y_plot(:,4); % gastric nitrosation rate
    mGnn_all(i,:)=interp1(t_rel,rate,time_points,'linear'); 
    cum_rate=cumtrapz(t_rel,rate); % total gastric nitrosation at that point in day
    mGnn_total(i,:)=interp1(t_rel,cum_rate,time_points,'linear'); 
    total_NN(i)=cum_rate(end); % total gastric nitrosation daily
end

save('population_baseline.mat','mGnn_all','mGnn_total','total_NN','food_NO3_total','food_NO2_total','water_NO3_total','water_NO2_total','NO3_total','NO2_total','vC_total','time_points','P','-v7.3');
end




