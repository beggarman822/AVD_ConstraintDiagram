%% AVD Sizing to Constraints – FAR Part 25 Compliant (with LDA line)
% Sources:
% - Roskam Vol I & II (Tables 4.3, 4.4, p.78, p.91, p.444)
% - Raymer (2018)
% - Imperial AVD Lecture Notes “main (1).pdf” (Thrust Lapse Model, p.82–84)
% - 14 CFR Part 25 §§25.119–25.125 (2025)
% - Airbus A321XLR data sheet and mission brief

clear; clc; close all

%% === Parameters from Brief ===
g      = 9.81;          
rho0   = 1.225;         
sigma  = 1;
M_cruise1 = 0.78;
M_cruise2 = 0.75;
M_max      = 0.82;       
h_cruise1 = 10700;      
h_cruise2 = 8840;       
h_loiter  = 5000/3.281; 
h_abs     = 42000/3.281;
TODA      = 1800;       
LDA       = 1800;       
wing_loading = 0:10:10000;

%% === Atmospheric properties ===
[~, cs1, ~, r1] = atmosisa(h_cruise1);
[~, cs2, ~, r2] = atmosisa(h_cruise2); 
[~, cs3, ~, r3] = atmosisa(h_loiter);
[~, cs4, ~, r4] = atmosisa(h_abs); 

rho_cruise1  = r1;                    
rho_cruise2  = r2;
rho_loiter   = r3;

V_cruise1 = M_cruise1 * cs1;
V_cruise2 = M_cruise2 * cs2;

%% === Weight fractions (Roskam Vol I) ===
w = [0.970 0.985 0.754 0.995 0.985 0.987 0.995 0.984 0.995 0.995];
[w1w0,w2w1,w3w2,w4w3,w5w4,w6w5,w7w6,w8w7,w9w8,w10w9] = deal(w(1),w(2),w(3),w(4),w(5),w(6),w(7),w(8),w(9),w(10));

%% === Aircraft parameters (A321XLR-based) ===
w0 = 115193;  
Sref = 152.6; % A321 Handbook          
w0S = (w0*g)/Sref;     
% Swet = 610;              
Ne = 2; 
% b = 36; % ICAO-4D Regulations for narrow-boddy jet and international regional airports with >= 1800m runway.
% wingAR = b^2/Sref;
wingAR = 9;
e = 0.717;                                  
K = 1/(pi*wingAR*e);                        

%% === Aerodynamic coefficients ===
LDmax  = 20.79543219;                       
CD0_clean = K/(4*LDmax^2);
CD0 = CD0_clean + 0.02;                     

%% === Stall speeds and CLmax values ===
% Va = 140*0.5144;                            
% Vs_L = Va/1.3;                              
% CLmax_L = 2*0.693688*w0S/(rho0*Vs_L^2);
% CLmax_TO = 0.8*CLmax_L;                     
% Vs_TO = sqrt(2*w0S/(rho0*CLmax_TO));

%% === Independent Clmax and corresponding Vs ===
CLmax_clean = 1.5;
CLmax_L = 2.8;
CLmax_TO = CLmax_L*0.8;
Vs_Cruise = sqrt(2*w0S*w1w0*w2w1/(rho_cruise1*CLmax_clean));
Vs_L = sqrt(2*w0S*w1w0*w2w1*w3w2/(rho0*CLmax_L));
Vs_TO = sqrt(2*w0S/(rho0*CLmax_TO));

%% === Thrust Lapse Model (Lecture Notes) ===
thrust_lapse_cruise1 = (rho_cruise1/rho0)^0.7;   
thrust_lapse_cruise2 = (rho_cruise2/rho0)^0.7;
thrust_lapse_loiter  = (rho_loiter/rho0)^0.7;
thrust_lapse_abs     = 1.439 * (rho_cruise1/rho0); 

%% === Takeoff constraint (Balanced Field Length) ===
TOP = TODA/(0.297 - 0.019*Ne);
tw_BFL = wing_loading./(TOP*CLmax_TO);
plot(wing_loading, tw_BFL,'-', 'LineWidth', 1.2); hold on;

%% === Climb constraints per FAR Part 25 (γ-required) ===
gamma_TO1  = 0.015; 
gamma_TO2  = 0.024;   
gamma_ENR = 0.011;   
gamma_APP = 0.021;   
gamma_LDG = 0.032;   

% --- 1. Initial Climb (OEI) ---
alpha_TO = w1w0;
beta_TO  = (rho0/rho0)^0.7;
V_TOclimb = 1.2 * Vs_TO;                    
tw_TOclimb = alpha_TO/beta_TO * ( ...
    gamma_TO1 + (0.5*rho0*V_TOclimb^2*CD0)./(alpha_TO*wing_loading) + ...
    (alpha_TO*wing_loading)./(0.5*rho0*V_TOclimb^2*pi*wingAR*e) );
plot(wing_loading, tw_TOclimb, ':', 'LineWidth', 1.2);

% --- 2. Transition Climb (OEI) ---
alpha_TO = w1w0;
beta_TO  = (rho0/rho0)^0.7;
V_TOclimb = 1.2 * Vs_TO;                    
tw_TOclimb = alpha_TO/beta_TO * ( ...
    gamma_TO2 + (0.5*rho0*V_TOclimb^2*CD0)./(alpha_TO*wing_loading) + ...
    (alpha_TO*wing_loading)./(0.5*rho0*V_TOclimb^2*pi*wingAR*e) );
plot(wing_loading, tw_TOclimb, ':', 'LineWidth', 1.2);

% --- 3. En-route Climb (OEI) ---
alpha_ENR = w1w0;
beta_ENR  = thrust_lapse_cruise2;
V_ENR = 1.25 * Vs_TO;                       
tw_ENR = alpha_ENR/beta_ENR * ( ...
    gamma_ENR + (0.5*rho_cruise2*V_ENR^2*CD0)./(alpha_ENR*wing_loading) + ...
    (alpha_ENR*wing_loading)./(0.5*rho_cruise2*V_ENR^2*pi*wingAR*e) );
plot(wing_loading, tw_ENR, ':', 'LineWidth', 1.2);

% --- 4. Approach Climb (OEI) ---
alpha_APP = w4w3*w3w2*w2w1*w1w0;
beta_APP  = (rho0/rho0)^0.7; 
V_APP = 1.4*Vs_L;                      
tw_APP = alpha_APP/beta_APP * ( ...
    gamma_APP + (0.5*rho0*V_APP^2*CD0)./(alpha_APP*wing_loading) + ...
    (alpha_APP*wing_loading)./(0.5*rho0*V_APP^2*pi*wingAR*e) );
plot(wing_loading, tw_APP, ':', 'LineWidth', 1.2);

% --- 5. Landing Climb (AEO) ---
alpha_LDG = w4w3*w3w2*w2w1*w1w0;
beta_LDG  = (rho0/rho0)^0.7;
V_LDG = 1.23 * Vs_L;                         
tw_LDG = alpha_LDG/beta_LDG * ( ...
    gamma_LDG + (0.5*rho0*V_LDG^2*CD0)./(alpha_LDG*wing_loading) + ...
    (alpha_LDG*wing_loading)./(0.5*rho0*V_LDG^2*pi*wingAR*e) );
plot(wing_loading, tw_LDG, ':', 'LineWidth', 1.2);

%% === Cruise constraints ===
alpha_cruise1 = w2w1*w1w0;
beta_cruise1 = thrust_lapse_cruise1;
tw_cruise1 = alpha_cruise1/beta_cruise1 * ...
   ((0.5*rho_cruise1*V_cruise1^2*CD0)./(alpha_cruise1*wing_loading) + ...
    (alpha_cruise1*wing_loading)./(0.5*rho_cruise1*V_cruise1^2*pi*wingAR*e));
plot(wing_loading, tw_cruise1, '--', 'LineWidth', 1.2);

alpha_cruise2 = w4w3*w3w2*w2w1*w1w0;
beta_cruise2 = thrust_lapse_cruise2;
tw_cruise2 = alpha_cruise2/beta_cruise2 * ...
   ((0.5*rho_cruise2*V_cruise2^2*CD0)./(alpha_cruise2*wing_loading) + ...
    (alpha_cruise2*wing_loading)./(0.5*rho_cruise2*V_cruise2^2*pi*wingAR*e));
plot(wing_loading, tw_cruise2, '--', 'LineWidth', 1.2);

%% === Cruise at Maximum Speed ===
rho_cruiseM = 1.225 * 0.337;
V_cruiseM = 0.82 * 299.4;
beta_cruiseM = thrust_lapse_cruise1;
alpha_cruiseM = w2w1*w1w0;
tw_cruiseM = alpha_cruiseM/beta_cruiseM * ...
   ((0.5*rho_cruiseM*V_cruiseM^2*CD0)./(alpha_cruiseM*wing_loading) + ...
    (alpha_cruiseM*wing_loading)./(0.5*rho_cruiseM*V_cruiseM^2*pi*wingAR*e));
plot(wing_loading, tw_cruiseM, '--', 'LineWidth', 1.2);

%% === Loiter constraint ===
alpha_loiter = w6w5*w5w4*w4w3*w3w2*w2w1*w1w0;
beta_loiter = thrust_lapse_loiter;
V_loiter = 125;
n = 1.1;
tw_loiter = alpha_loiter/beta_loiter * ...
   ((0.5*rho_loiter*V_loiter^2*CD0)./(alpha_loiter*wing_loading) + ...
    (alpha_loiter*n^2*wing_loading)./(0.5*rho_loiter*V_loiter^2*pi*wingAR*e));
plot(wing_loading, tw_loiter, '--', 'LineWidth', 1.2);

%% === Absolute ceiling constraint ===
sigma_ac = 0.223;
beta_ac = thrust_lapse_abs; 
tw_ac = (1/sigma_ac) * sqrt(CD0/(pi*wingAR*e));
plot([0 10000], [tw_ac tw_ac], '-', 'LineWidth', 1.2);

%% === Stall constraints (TO & LDG & Cruise) ===
ws_stall_TO = 0.5*rho0*Vs_TO^2*CLmax_TO;
ws_stall_L  = 0.5*rho0*Vs_L^2*CLmax_L;
ws_stall_cruise = 0.5 * rho_cruise1 * Vs_Cruise^2 * CLmax_clean;
plot([ws_stall_TO ws_stall_TO], [0 1], '-', 'LineWidth', 1.2);
plot([ws_stall_L ws_stall_L], [0 1], '-', 'LineWidth', 1.2);
plot([ws_stall_cruise ws_stall_cruise], [0 1], '-', 'LineWidth', 1.2);

%% === ALD Landing constraint (FAR 25.125) ===
ALD = 3/5 * LDA;  % per FAR 25 (approx. 60% of runway)
Sa = 305;         % empirical safety allowance (Raymer)
Kr = 1;           % no reversers
ws_L = CLmax_L*((ALD-Sa)/(0.51*Kr));
plot([ws_L ws_L], [0 1], '-', 'LineWidth', 1.2);

%% === Layout and legend ===
xlabel('W_0/S_{ref} (Wing Loading) [N/m^2]');
ylabel('T/W (Thrust-to-Weight Ratio)');
title('Constraint Diagram with FAR 25 Climb Gradients and Thrust Lapse (\sigma^{0.7})');
grid on; xlim([0 10000]); ylim([0 1]);

legend('BFL Takeoff', ...
       'Initial Climb', ...
       'Transition Climb', ...
       'En-route Climb', ...
       'Approach Climb', ...
       'Landing Climb', ...
       'Cruise 1', ...
       'Cruise 2', ...
       'Cruise @ M_{max}=0.82', ...
       'Loiter', ...
       'Absolute Ceiling', ...
       'Stall @ Takeoff', ...
       'Stall @ Landing', ...
       'Stall @ Cruise', ...
       'ALD Landing');
