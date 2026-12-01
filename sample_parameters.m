function p=sample_parameters()

%% sample body mass

mass=max(40,min(120,75+12*randn)); % kg, truncated normal
p.mass=mass;

M_ref=75; % kg, reference body mass
scale=mass/M_ref;
%% mass dependent physiology

p.VP=15*scale*lognrnd(0,0.2); % Plasma volume, median multiplier = 1, 
p.VSI=0.8*scale*lognrnd(0,0.2); % Small intestine
p.VSG=0.02*scale*lognrnd(0,0.2); % Salivary gland
 
p.Qc=0.05*scale^0.75*lognrnd(0,0.2); % Clearance
p.Rend=7e-4*scale^0.75*lognrnd(0,0.2); % Endogenous production

%% mass dependent drinking-food intake

% food
p.qmb=0.0126*scale^0.75; % breakfast
p.qml=0.0129*scale^0.75; % lunch
p.qmd=0.012*scale^0.75; % dinner

% drinking
p.qdb=p.qmb; % breakfast
p.qdl=p.qml; % lunch
p.qdd=p.qmd; % dinner
p.qd1=0.0198*scale^0.75; % other

%% other non-mass dependent parameters
p.kG0=2.5e-2*lognrnd(0,0.2); % Gastric emptying rate
p.QSG=8.4e-4*lognrnd(0,0.2); % Salivary gland flow rate
p.fret=betarnd(60,20); % Fraction of nitrate retained in saliva 
p.pSIna=1e-1*lognrnd(0,0.2); % Small intestine permeability
p.kn0=5e-1*lognrnd(0,0.25); % Gastric nitrosation rate
p.ka0=5e-2*lognrnd(0,0.25); % Uptake to saliva from plasma
p.kin=5e-4*lognrnd(0,0.2); % Rate of nitrate absorption

% dietary intake
p.cEna=1.5*lognrnd(0,0.7); 
p.cEni=2.5e-2*lognrnd(0,0.7); 
p.cDna=2.5e-1*lognrnd(0,0.7); 
p.cDni=1e-2*lognrnd(0,0.7); 
p.cEam=0.1; 
p.cDam=0; 
p.cEasc=7.5e-1*lognrnd(0,0.7); 
p.cDasc=0;

% meal times
p.tmbs=480; 
p.tmbe=500; 
p.tmls=720; 
p.tmle=745; 
p.tmds=1080; 
p.tmde=1120; 

% vitamin C supplementation
p.tasc=420+(1440-420)*rand;
p.masc=0;%randsample([0],1); %randsample([0 1 2 3 4 5],1); 

% drinking events
p.td1s=630; 
p.td1e=640; 
p.td2s=960; 
p.td2e=970; 
p.td3s=1320; 
p.td3e=1330; 

% gastric emptying
p.VGlp=0.15; 
p.VGup=0.5; 
p.kG_left_min=0.0; 
p.kG_right_min=0.015; 
p.steep_left=20; 
p.steep_right=20; 
p.Vdecays=0.1; 
p.Vdecaye=0.5; 
p.tau=0.1; 
p.steep=5;  
end

