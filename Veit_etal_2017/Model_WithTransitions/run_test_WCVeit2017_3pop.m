% Execution
clearvars;clc

disp('Simulation started')

% alpha : 0(PV active); 1(SOM active); 0.5(Both active -- collective dynamics)
alpha = 0.5; 

iEL4         = 1.2;
surroundSize = 2.5;

newWCParams.W_EE_L4  = 1.0;
newWCParams.W_SOM_L4 = 0.0;
newWCParams.W_PV_L4  = 0.0;

% Run simulation
test_WCVeit2017_3pop(iEL4, surroundSize, 1, newWCParams, alpha);