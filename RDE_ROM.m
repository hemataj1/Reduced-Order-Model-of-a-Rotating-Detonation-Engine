clear; clc; close all;


%% ================== GEOMETRY ==================
par.r_mean = 0.08;              % mean annulus radius [m]
par.h_ch   = 0.010;             % chamber height [m]
par.w_ch   = 0.005;             % chamber width  [m]
par.A_ch   = par.h_ch * par.w_ch;   % chamber cross-section area [m^2]

% CELL GRID
par.N_inj  = 80;                % number of injectors (= number of cells)
par.dtheta = 2*pi / par.N_inj;  % angular width per cell [rad]
par.ds     = par.r_mean * par.dtheta;  % arc length per cell [m]
par.V_cell = par.A_ch * par.ds;  % cell volume [m^3]
par.theta_inj = ((1:par.N_inj)' - 0.5) * par.dtheta;  % location of injector centre [rad]

% INJECTOR
par.A_inj_ox = 0.8e-5;
par.A_inj_f  = 0.2e-5;
par.L_inj   = 0.005;
par.D_h     = 0.003;           % hydraulic diameter [m]
par.f_fric  = 0.008;
par.K_loss  = 1.5;
par.K_total = par.f_fric * par.L_inj / par.D_h + par.K_loss;

par.K_back_mult = 4.0;         % loss multiplier for backflow
par.Cd_back     = 0.25;        % effective discharge coeff for backflow

%% ================== PLENUMS ==================
par.V_plen_ox    = 0.1;           % Ox plenum volume [m^3] (100 Liters - Infinite Reservoir)
par.V_plen_f     = 0.05;          % Fuel plenum volume [m^3] (50 Liters - Infinite Reservoir)

par.P_supply_ox  = 3.0e6;
par.T_supply_ox  = 300;
par.mdot_sup_ox  = 1.8;           % Constant Oxidizer Supply Mass Flow Rate [kg/s]

par.P_supply_f   = 3.0e6;
par.T_supply_f   = 300;
par.mdot_sup_f   = 0.3;           % Constant Fuel Supply Mass Flow Rate [kg/s]

%% ================== EXHAUST ==================
par.P_amb   = 1.01e5;               % Ambient pressure [Pa]
par.Cd_exit = 0.9;                     % Discharge coefficient for exhaust
A_exit_total = 15 * par.A_ch;           % Total desired exhaust nozzle area for the entire engine (15x channel cross-section)
par.A_exit = A_exit_total / par.N_inj;

%% ================== THERMODYNAMIC PARAMETERS ==================
par.OF_stoich = 4.0;            % Stoichiometric Oxygen/Fuel mass ratio
par.q = 4.7797e6;                  % Phenomenological heat release [J/kg]




%% ================== INITIAL CONDITIONS ==================
par.T_fill = 300;                      % Initial fill temperature [K]
par.P_fill = 101000;                   % Initial fill pressure [Pa] (Ambient)

% Initial Energies of combustion chamber
Y_ox = par.OF_stoich / (1 + par.OF_stoich);      % Fuel-Oxydizer Mass Fractions
Y_f  = 1 / (1 + par.OF_stoich);                  % Fuel-Oxydizer Mass Fractions

[~,~,e_ox, R_ox] = NASA_poly(par.T_fill, 1);     %NASA_poly(T, spec), where spec = 1: O2, 2: CH4, 3: Product mixture, 4: CO2, 5: H2O
[~,~,e_f, R_f]   = NASA_poly(par.T_fill, 2);     %NASA_poly(T, spec), where spec = 1: O2, 2: CH4, 3: Product mixture, 4: CO2, 5: H2O

R_mix = Y_ox * R_ox + Y_f * R_f;
e_mix = Y_ox * e_ox + Y_f * e_f;

rho_fill = par.P_fill / (R_mix * par.T_fill);
m0 = rho_fill * par.V_cell;
E0 = m0 * e_mix;


cell_m    = m0  * ones(par.N_inj, 1);
cell_E    = E0  * ones(par.N_inj, 1);
cell_m_ox = m0 * Y_ox * ones(par.N_inj, 1);
cell_m_f  = m0 * Y_f  * ones(par.N_inj, 1);
cell_T    = par.T_fill * ones(par.N_inj, 1); % Temperature guess array



% Plenums & Supply steady state
[cp_sup_ox,h_sup_ox,e_sup_ox,R_sup_ox] = NASA_poly(par.T_supply_ox, 1);
par.h_supply_ox = h_sup_ox;
rho_plen0_ox = par.P_supply_ox / (R_sup_ox * par.T_supply_ox);
plen_m_ox    = rho_plen0_ox * par.V_plen_ox;
plen_E_ox    = plen_m_ox * e_sup_ox;
plen_T_ox    = par.T_supply_ox;

% Constant supply mass flow rate boundary condition
[cp_sup_f,h_sup_f,e_sup_f,R_sup_f] = NASA_poly(par.T_supply_f, 2);
par.h_supply_f = h_sup_f;
rho_plen0_f  = par.P_supply_f / (R_sup_f * par.T_supply_f);
plen_m_f     = rho_plen0_f * par.V_plen_f;
plen_E_f     = plen_m_f * e_sup_f;
plen_T_f     = par.T_supply_f;



% Injector steady-state
u_ss_ox = sqrt(2 * max(par.P_supply_ox - par.P_fill, 0) / (rho_plen0_ox * par.K_total));
inj_u_ox = u_ss_ox * ones(par.N_inj, 1);

u_ss_f = sqrt(2 * max(par.P_supply_f - par.P_fill, 0) / (rho_plen0_f * par.K_total));
inj_u_f = u_ss_f * ones(par.N_inj, 1);

theta_w = 0;
last_det_cell = 0;

%% ================== TIME INTEGRATION ==================
dt      = 0.5e-6;
t_end   = 0.004;
N_steps = round(t_end / dt);
t       = 0;

N_save = 20;
max_snaps = ceil(N_steps/N_save) + 1;
t_hist      = zeros(max_snaps,1);
P_hist      = zeros(max_snaps, par.N_inj);
fox_hist    = zeros(max_snaps, par.N_inj);
ff_hist     = zeros(max_snaps, par.N_inj);
T_hist      = zeros(max_snaps, par.N_inj);
P_plen_ox_hist = zeros(max_snaps, 1);
P_plen_f_hist  = zeros(max_snaps, 1);
mdot_ox_hist   = zeros(max_snaps, par.N_inj);
mdot_f_hist    = zeros(max_snaps, par.N_inj);

snap = 1;
t_hist(1)        = 0;
P_hist(1,:)      = cell_pressure_arr(cell_E, cell_m, cell_m_ox, cell_m_f, cell_T, par)';
fox_hist(1,:)    = (cell_m_ox ./ cell_m)';
ff_hist(1,:)     = (cell_m_f ./ cell_m)';
T_hist(1,:)      = cell_T';
P_plen_ox_hist(1)= par.P_supply_ox;
P_plen_f_hist(1) = par.P_supply_f;

last_lap   = 0;
lap_count  = 0;

fprintf('Starting simulation (t_end=%.1f ms)...\n', t_end*1e3);
tic;






for step = 1:N_steps
    % --- RK4 ---
    [k1_m, k1_E, k1_mox, k1_mf, k1_iu_ox, k1_iu_f, k1_pm_ox, k1_pE_ox, k1_pm_f, k1_pE_f, mdot_ox_s, mdot_f_s, cell_T, plen_T_ox, plen_T_f] = ...
        rhs_rom(cell_m, cell_E, cell_m_ox, cell_m_f, inj_u_ox, inj_u_f, plen_m_ox, plen_E_ox, plen_m_f, plen_E_f, cell_T, plen_T_ox, plen_T_f, par);

    [k2_m, k2_E, k2_mox, k2_mf, k2_iu_ox, k2_iu_f, k2_pm_ox, k2_pE_ox, k2_pm_f, k2_pE_f, ~, ~, cell_T, plen_T_ox, plen_T_f] = ...
        rhs_rom(cell_m+0.5*dt*k1_m, cell_E+0.5*dt*k1_E, cell_m_ox+0.5*dt*k1_mox, cell_m_f+0.5*dt*k1_mf, ...
        inj_u_ox+0.5*dt*k1_iu_ox, inj_u_f+0.5*dt*k1_iu_f, plen_m_ox+0.5*dt*k1_pm_ox, plen_E_ox+0.5*dt*k1_pE_ox, ...
        plen_m_f+0.5*dt*k1_pm_f, plen_E_f+0.5*dt*k1_pE_f, cell_T, plen_T_ox, plen_T_f, par);

    [k3_m, k3_E, k3_mox, k3_mf, k3_iu_ox, k3_iu_f, k3_pm_ox, k3_pE_ox, k3_pm_f, k3_pE_f, ~, ~, cell_T, plen_T_ox, plen_T_f] = ...
        rhs_rom(cell_m+0.5*dt*k2_m, cell_E+0.5*dt*k2_E, cell_m_ox+0.5*dt*k2_mox, cell_m_f+0.5*dt*k2_mf, ...
        inj_u_ox+0.5*dt*k2_iu_ox, inj_u_f+0.5*dt*k2_iu_f, plen_m_ox+0.5*dt*k2_pm_ox, plen_E_ox+0.5*dt*k2_pE_ox, ...
        plen_m_f+0.5*dt*k2_pm_f, plen_E_f+0.5*dt*k2_pE_f, cell_T, plen_T_ox, plen_T_f, par);

    [k4_m, k4_E, k4_mox, k4_mf, k4_iu_ox, k4_iu_f, k4_pm_ox, k4_pE_ox, k4_pm_f, k4_pE_f, ~, ~, cell_T, plen_T_ox, plen_T_f] = ...
        rhs_rom(cell_m+dt*k3_m, cell_E+dt*k3_E, cell_m_ox+dt*k3_mox, cell_m_f+dt*k3_mf, ...
        inj_u_ox+dt*k3_iu_ox, inj_u_f+dt*k3_iu_f, plen_m_ox+dt*k3_pm_ox, plen_E_ox+dt*k3_pE_ox, ...
        plen_m_f+dt*k3_pm_f, plen_E_f+dt*k3_pE_f, cell_T, plen_T_ox, plen_T_f, par);

    cell_m    = cell_m    + (dt/6)*(k1_m    + 2*k2_m    + 2*k3_m    + k4_m);
    cell_E    = cell_E    + (dt/6)*(k1_E    + 2*k2_E    + 2*k3_E    + k4_E);
    cell_m_ox = cell_m_ox + (dt/6)*(k1_mox  + 2*k2_mox  + 2*k3_mox  + k4_mox);
    cell_m_f  = cell_m_f  + (dt/6)*(k1_mf   + 2*k2_mf   + 2*k3_mf   + k4_mf);
    inj_u_ox  = inj_u_ox  + (dt/6)*(k1_iu_ox+ 2*k2_iu_ox+ 2*k3_iu_ox+ k4_iu_ox);
    inj_u_f   = inj_u_f   + (dt/6)*(k1_iu_f + 2*k2_iu_f + 2*k3_iu_f + k4_iu_f);
    plen_m_ox = plen_m_ox + (dt/6)*(k1_pm_ox+ 2*k2_pm_ox+ 2*k3_pm_ox+ k4_pm_ox);
    plen_E_ox = plen_E_ox + (dt/6)*(k1_pE_ox+ 2*k2_pE_ox+ 2*k3_pE_ox+ k4_pE_ox);
    plen_m_f  = plen_m_f  + (dt/6)*(k1_pm_f + 2*k2_pm_f + 2*k3_pm_f + k4_pm_f);
    plen_E_f  = plen_E_f  + (dt/6)*(k1_pE_f + 2*k2_pE_f + 2*k3_pE_f + k4_pE_f);

    % Floors
    cell_m    = max(cell_m, 1e-10);
    cell_m_ox = max(min(cell_m_ox, cell_m), 0);
    cell_m_f  = max(min(cell_m_f, cell_m), 0);
    plen_m_ox = max(plen_m_ox, 1e-10);
    plen_m_f  = max(plen_m_f, 1e-10);

    % Acoustic Injector clamp
    % Approximately 400 m/s for cold gas limiter
    inj_u_ox   = max(min(inj_u_ox, 400), -400);
    inj_u_f    = max(min(inj_u_f,  400), -400);

    %  Wave Kinematics 
    theta_w_old = theta_w;
    next_cell = mod(last_det_cell, par.N_inj) + 1;
    f_next = (cell_m_ox(next_cell) + cell_m_f(next_cell)) / cell_m(next_cell);

    if f_next > 0.01
        D_wave = 2488;              % Thermally perfect CJ wave speed for stoichiometric CH4/O2 at 4169K (NASA CEA results)

    else
        D_wave = 600;
    end

    theta_w = theta_w + D_wave * dt / par.r_mean;

    while true
        next_cell = mod(last_det_cell, par.N_inj) + 1;
        theta_cell = par.theta_inj(next_cell);
        theta_cell_eff = theta_cell + floor(theta_w / (2*pi)) * 2*pi;
        if theta_cell_eff < theta_w_old
            theta_cell_eff = theta_cell_eff + 2*pi;
        end
        if theta_w >= theta_cell_eff
            [cell_E, cell_T, cell_m_ox, cell_m_f] = apply_detonation(next_cell, cell_E, cell_T, cell_m_ox, cell_m_f, par);
            last_det_cell = next_cell;
        else
            break;
        end
    end

    current_lap = floor(theta_w / (2*pi));
    if current_lap > last_lap
        last_lap = current_lap;
        lap_count = lap_count + 1;
        fprintf('  --- LAP %2d (t=%.3f ms) ---\n', lap_count, t*1e3);
    end

    t = t + dt;

    if mod(step, N_save) == 0
        snap = snap + 1;
        if snap <= max_snaps
            t_hist(snap)     = t;
            P_hist(snap,:)   = cell_pressure_arr(cell_E, cell_m, cell_m_ox, cell_m_f, cell_T, par)';
            fox_hist(snap,:) = (cell_m_ox ./ cell_m)';
            ff_hist(snap,:)  = (cell_m_f ./ cell_m)';
            T_hist(snap,:)   = cell_T';

            plen_P_ox = max(plen_m_ox * 259.83 * plen_T_ox / par.V_plen_ox, 1e4);
            plen_P_f  = max(plen_m_f  * 518.36 * plen_T_f  / par.V_plen_f, 1e4);

            P_plen_ox_hist(snap) = plen_P_ox;
            P_plen_f_hist(snap)  = plen_P_f;
            mdot_ox_hist(snap,:) = mdot_ox_s';
            mdot_f_hist(snap,:)  = mdot_f_s';
        end
    end
end

elapsed = toc;
fprintf('Done. %.1f s elapsed, %d laps\n', elapsed, lap_count);




%% HISTORY TRUNCATION AND PLOTTING 

snap = min(snap, max_snaps);
t_hist     = t_hist(1:snap);
P_hist     = P_hist(1:snap,:);
fox_hist   = fox_hist(1:snap,:);
ff_hist    = ff_hist(1:snap,:);
T_hist     = T_hist(1:snap,:);
P_plen_ox_hist = P_plen_ox_hist(1:snap);
P_plen_f_hist  = P_plen_f_hist(1:snap);
mdot_ox_hist = mdot_ox_hist(1:snap,:);
mdot_f_hist  = mdot_f_hist(1:snap,:);

theta_deg = par.theta_inj * 180/pi;











% 1. Pressure heatmap
figure('Name','Thermo-ROM — Pressure','Position',[50 50 800 300]);
imagesc(theta_deg, t_hist*1e3, P_hist/1e6); set(gca,'YDir','normal');
xlabel('\theta [deg]'); ylabel('Time [ms]'); title('Chamber Pressure Evolution [MPa]'); colormap(jet); colorbar;

% 2. Temperature heatmap
figure('Name','Thermo-ROM — Temperature','Position',[50 420 800 300]);
imagesc(theta_deg, t_hist*1e3, T_hist); set(gca,'YDir','normal');
xlabel('\theta [deg]'); ylabel('Time [ms]'); title('Chamber Temperature [K]');
colormap(hot); colorbar; caxis([1000 4000]);

% 3. Equivalence Ratio
O_F_ratio = fox_hist ./ (ff_hist + 1e-12);
EquivalenceRatio = (par.OF_stoich) ./ O_F_ratio;
EquivalenceRatio(ff_hist < 0.01 & fox_hist < 0.01) = 0; % Burned regions
figure('Name','Thermo-ROM — Equivalence Ratio','Position',[900 420 800 300]);
imagesc(theta_deg, t_hist*1e3, EquivalenceRatio); set(gca,'YDir','normal'); caxis([0 2]);
xlabel('\theta [deg]'); ylabel('Time [ms]'); title('Equivalence Ratio (1 = Stoich)');
colormap(parula); colorbar;

% 4. Backflow Dynamics
backflow_ox_total = sum(min(mdot_ox_hist, 0), 2) * 1e3;
backflow_f_total  = sum(min(mdot_f_hist, 0), 2) * 1e3;
figure('Name','Thermo-ROM — Backflow Dynamics','Position',[900 50 800 300]);
plot(t_hist*1e3, backflow_ox_total, 'b-', 'LineWidth', 1.5); hold on;
plot(t_hist*1e3, backflow_f_total, 'r-', 'LineWidth', 1.5);
legend('Oxidizer Backflow', 'Fuel Backflow', 'Location', 'SouthWest');
xlabel('Time [ms]'); ylabel('Backflow Rate [g/s]'); title('Total Injector Backflow'); grid on;

% 5. Local Oxidizer Mass Flow (Cell 1 vs Cell 40)
figure('Name','Thermo-ROM — Local Oxidizer Mass Flow','Position',[50 790 800 300]);
plot(t_hist*1e3, mdot_ox_hist(:,1)*1e3, 'b-', 'LineWidth', 1.5); hold on;
plot(t_hist*1e3, mdot_ox_hist(:,40)*1e3, 'g-', 'LineWidth', 1.5);
yline(0, 'k--', 'LineWidth', 1.5); % Reference line for exactly zero flow
legend('Cell 1 (0 deg)', 'Cell 40 (180 deg)', 'Zero Flow', 'Location', 'SouthEast');
xlabel('Time [ms]'); ylabel('Oxidizer Mass Flow Rate [g/s]'); title('Local Injector Backflow: Phase Lag'); grid on;
