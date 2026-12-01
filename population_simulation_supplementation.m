function population_simulation_supplementation
clc;
clear;
close all;
format long;
beep off;

%% Load baseline population
load('population_baseline.mat','P','time_points'); 
n_individuals=numel(P);
VG0=0.1; % initial gastric volume
mass=[P.mass]';

%% Settings
tstart=0;
tend=2*1440; % 2 days
n_intervals=1000;
dt=(tend-tstart)/n_intervals;

%% Define dosing scenarios

dose_scenarios={struct('name','1dose','times',19.5*60), % 7:30 PM
%struct('name','2half','times',[13*60,19.5*60]), % 1 PM + 7:30 PM
struct('name','3third','times',[9*60,13*60,19.5*60]) % 9 AM + 1 PM + 7:30 PM
};

%% Loop over total daily doses m=0,1,2,3,4,5

for total_masc=[0:5,10]
    fprintf('Running total dose m = %d\n',total_masc);
    
    %% loop over dosing scenarios
    for d=1:numel(dose_scenarios)
        scenario=dose_scenarios{d};
        fprintf('Scenario: %s\n', scenario.name);

        mGnn_all_supp=zeros(n_individuals,numel(time_points));
        mGnn_total_supp=zeros(n_individuals,numel(time_points));
        total_NN_supp=zeros(n_individuals,1);

        %% Loop over individuals in parallel
        parfor i=1:n_individuals
            p=P(i);               % reuse individual's parameters
            p.masc=total_masc;    % total daily dose
            p.tasc=scenario.times; % dosing times

            y0=[VG0,0,0,0,0,0,0,0,0,0];
            t=[];
            y=[];

            opts=odeset('Mass', @(t,y) mass_matrix(t,y,p.VSI,p.VP,p.VSG),'RelTol',1e-6,'AbsTol',1e-9);

            %% ODE integration over intervals
            for j=0:n_intervals-1
                tspan=[j*dt, (j+1)*dt];
                [tsol, ysol] = ode15s(@(t,y) nitrate_differential_equations(t,y,p.kG0,p.cEna,p.QSG,p.fret,p.pSIna,p.Qc,p.kn0,...
                    p.VSI,p.VP,p.cEni,p.cDna,p.cDni,p.cEam,p.cDam,p.cEasc,p.cDasc,p.ka0,p.tmbs,p.tmbe,p.tmls,p.tmle,p.tmds,p.tmde,p.qmb,p.qml,p.qmd,p.qdb,p.qdl,p.qdd,...
                    p.tasc,p.masc,p.td1s,p.td1e,p.td2s,p.td2e,p.td3s,p.td3e,p.qd1,p.Rend,p.VGlp,p.VGup,p.kG_left_min,p.kG_right_min,p.steep_left,p.steep_right,...
                    p.Vdecays,p.Vdecaye,p.tau,p.steep,p.kin,p.VSG),tspan,y0,opts);

                if j==0
                    t=tsol;
                    y=ysol;
                else
                    t=[t;tsol(2:end)];
                    y=[y;ysol(2:end,:)];
                end
                y0=ysol(end,:);
            end

            t=t(:);
            kn_all=zeros(size(t));
            for k=1:numel(t)
                VG=y(k,1);
                transition=0.5*(1+tanh(p.steep*(VG-p.Vdecays)));
                kn_all(k)=p.kn0*exp(-transition*(VG-p.Vdecays)/p.tau);
            end

            % Remove spin-up
            idx=t>=1440;
            t_rel=t(idx)-1440;
            y_plot=y(idx,:);
            kn_plot=kn_all(idx);

            % Rate and cumulative NOC formation
            rate=kn_plot(:).*y_plot(:,1).*y_plot(:,3).*y_plot(:,4);
            cum_rate=cumtrapz(t_rel,rate);
            mGnn_all_supp(i,:)=interp1(t_rel,rate,time_points,'linear');
            mGnn_total_supp(i,:)=interp1(t_rel,cum_rate,time_points,'linear');
            total_NN_supp(i)=cum_rate(end);
        end
        
        filename=sprintf('population_supp_m%d_%s.mat',total_masc,scenario.name);
        save(filename,'mGnn_all_supp','mGnn_total_supp','total_NN_supp','time_points','mass','-v7.3');
        fprintf('Saved %s\n',filename);
    end
end

end

