function dy = eqn_WCVeit2017_3pop(y, noise, wcParams, stimParams)

dy = zeros(3, 1);

rE   = y(1);
rSOM = y(2);
rPV  = y(3);

curr_iEL4  = max(0, stimParams.eL4  + noise(1));
curr_iEL23 = max(0, stimParams.eL23 + noise(2));

% Dynamic stochastic gating for transient dual-gamma bursts in the collective regime
if wcParams.W_E_SOM > 0 && wcParams.W_E_PV > 0 && numel(noise) >= 3
    alpha_t     = 1 / (1 + exp(-stimParams.beta_burst * noise(3)));    
    g_SOM       = alpha_t;
    g_PV        = 1.0 - alpha_t;
    tau_SOM_eff = wcParams.tau_SOM * g_SOM + wcParams.tau_E * g_PV;
else
    g_SOM       = 1.0;
    g_PV        = 1.0;
    tau_SOM_eff = wcParams.tau_SOM;
end

inp_E = wcParams.W_EE*rE - (g_SOM * wcParams.W_E_SOM)*rSOM - (g_PV * wcParams.W_E_PV)*rPV ...
    + wcParams.W_EE_L4*curr_iEL4 + wcParams.W_EE_L23*curr_iEL23;

inp_SOM = (g_SOM * wcParams.W_SOM_E)*rE - wcParams.W_SOM_SOM*rSOM - wcParams.W_SOM_PV*rPV ...
    + (g_SOM * wcParams.W_SOM_L4)*curr_iEL4 + (g_SOM * wcParams.W_SOM_L23)*curr_iEL23;

inp_PV = (g_PV * wcParams.W_PV_E)*rE - (g_SOM * wcParams.W_PV_SOM)*rSOM - wcParams.W_PV_PV*rPV ...
    + (g_PV * wcParams.W_PV_L4)*curr_iEL4 + (g_PV * wcParams.W_PV_L23)*curr_iEL23;

dy(1) = ( -rE   + threshLinear(inp_E,   wcParams.theta_E,   wcParams.m_E)   ) / wcParams.tau_E;
dy(2) = ( -rSOM + threshLinear(inp_SOM, wcParams.theta_SOM, wcParams.m_SOM) ) / tau_SOM_eff;
dy(3) = ( -rPV  + threshCubic(inp_PV,   wcParams.theta_PV,  wcParams.m_PV)  ) / wcParams.tau_PV;

end

function g = threshLinear(x, theta, m)
if x < theta
    g = 0;
elseif x < theta + 1/m
    g = m * (x - theta);
else
    g = 1;
end
end

function g = threshCubic(x, theta, m)
if x < theta
    g = 0;
else
    g = min(1, m * (x - theta)^3);
end
end