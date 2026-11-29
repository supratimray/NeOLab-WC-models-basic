function dy = eqn_WCVeit2017_3pop(y, noise, wcParams, stimParams)

dy = zeros(3, 1);

rE   = y(1);
rSOM = y(2);
rPV  = y(3);

curr_iEL4  = max(0, stimParams.eL4  + noise(1));
curr_iEL23 = max(0, stimParams.eL23 + noise(2));

inp_E = wcParams.W_EE*rE - wcParams.W_E_SOM*rSOM - wcParams.W_E_PV*rPV ...
    + wcParams.W_EE_L4*curr_iEL4 + wcParams.W_EE_L23*curr_iEL23;

inp_SOM = wcParams.W_SOM_E*rE - wcParams.W_SOM_SOM*rSOM - wcParams.W_SOM_PV*rPV ...
    + wcParams.W_SOM_L4*curr_iEL4 + wcParams.W_SOM_L23*curr_iEL23;

inp_PV = wcParams.W_PV_E*rE - wcParams.W_PV_SOM*rSOM - wcParams.W_PV_PV*rPV ...
    + wcParams.W_PV_L4*curr_iEL4 + wcParams.W_PV_L23*curr_iEL23;

dy(1) = ( -rE   + threshLinear(inp_E,   wcParams.theta_E,   wcParams.m_E)   ) / wcParams.tau_E;
dy(2) = ( -rSOM + threshLinear(inp_SOM, wcParams.theta_SOM, wcParams.m_SOM) ) / wcParams.tau_SOM;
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
