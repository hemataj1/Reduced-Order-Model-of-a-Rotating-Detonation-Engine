
function [dm, dE, dm_ox, dm_f, diu_ox, diu_f, dpm_ox, dpE_ox, dpm_f, dpE_f, mdot_ox_all, mdot_f_all, cell_T, plen_T_ox, plen_T_f] = ...
    rhs_rom(cell_m, cell_E, cell_m_ox, cell_m_f, inj_u_ox, inj_u_f, plen_m_ox, plen_E_ox, plen_m_f, plen_E_f, cell_T_g, plen_T_ox_g, plen_T_f_g, par)

Ni = par.N_inj;
Vc = par.V_cell;


% Find new value of T and update thermodynamic properties for the current cell
[cell_T, R_mix, cp_mix, h_cell_mix] = solve_T(cell_E, cell_m, cell_m_ox, cell_m_f, cell_T_g);
[plen_T_ox, plen_R_ox, plen_cp_ox, plen_h_ox] = solve_T(plen_E_ox, plen_m_ox, plen_m_ox, 0, plen_T_ox_g);
[plen_T_f, plen_R_f, plen_cp_f, plen_h_f]  = solve_T(plen_E_f, plen_m_f, 0, plen_m_f, plen_T_f_g);

cv_mix = cp_mix - R_mix;
g_cell = cp_mix ./ cv_mix;

p_cell = max(cell_m .* R_mix .* cell_T ./ Vc, 1e3);


%% Supply flow (Constant boundary condition)
h_sup_ox = par.h_supply_ox;
h_sup_f  = par.h_supply_f;

mdot_sup_ox = par.mdot_sup_ox;
mdot_sup_f  = par.mdot_sup_f;




%% Plenum dynamics
plen_g_ox = plen_cp_ox / (plen_cp_ox - plen_R_ox);                          % gamma  = Cp/Cv
plen_P_ox = max(plen_m_ox * plen_R_ox * plen_T_ox / par.V_plen_ox, 1e4);    % Capped floor of 10000 Pa. P = mRT/V (IDEAL GAS)
plen_rho_ox = max(plen_m_ox / par.V_plen_ox, 0.01);                         % Capped floor of 0.01 kg/m^3. rho = m/V

plen_g_f = plen_cp_f / (plen_cp_f - plen_R_f);
plen_P_f = max(plen_m_f * plen_R_f * plen_T_f / par.V_plen_f, 1e4);
plen_rho_f = max(plen_m_f / par.V_plen_f, 0.01);




%% Injector dynamics
% Injector Choke Limits (Mach = 1, isentropic properties)
T_static_ox = plen_T_ox / (1 + (plen_g_ox - 1)/2);                         % Static Temperature at choked exit. T_static = T_0 / (1 + ((gamma-1)/2)*M^2) at M=1
inj_u_choked_ox = sqrt(plen_g_ox * plen_R_ox * T_static_ox);                 % Critical Velocity at exit of injector. u_critical = sqrt(gamma*R*T_static) at M=1
inj_rho_choked_ox = plen_rho_ox * (1 + (plen_g_ox - 1)/2)^(-1 / (plen_g_ox - 1)); % Critical density at exit of injector. rho = rho_0 * (1 + ((gamma-1)/2)*M^2)^(-1/(gamma-1)) at M=1

T_static_f = plen_T_f / (1 + (plen_g_f - 1)/2);                              % Static Temperature at choked exit. T_static = T_0 / (1 + ((gamma-1)/2)*M^2) at M=1
inj_u_choked_f = sqrt(plen_g_f * plen_R_f * T_static_f);                     % Critical Velocity at exit of injector. u_critical = sqrt(gamma*R*T_static) at M=1
inj_rho_choked_f = plen_rho_f * (1 + (plen_g_f - 1)/2)^(-1 / (plen_g_f - 1));     % Critical density at exit of injector. rho = rho_0 * (1 + ((gamma-1)/2)*M^2)^(-1/(gamma-1)) at M=1


% Initialising arrays
diu_ox = zeros(Ni, 1); 
diu_f = zeros(Ni, 1);
dm = zeros(Ni, 1); 
dE = zeros(Ni, 1);
dm_ox = zeros(Ni, 1); 
dm_f = zeros(Ni, 1);
mdot_ox_all = zeros(Ni, 1); 
mdot_f_all = zeros(Ni, 1);

sum_mdot_ox = 0; 
sum_mdotH_ox = 0;
sum_mdot_f = 0; 
sum_mdotH_f = 0;



for j = 1:Ni
    % Oxidizer Inj
    u_ox = inj_u_ox(j);
    if u_ox >= 0
        rho_eff = plen_rho_ox;
        K_eff = par.K_total;
        Cd_eff = 1.0;
        h_flow_ox = plen_h_ox;
        pure_ox = 1.0;
        pure_f = 0.0;
    else
        rho_eff = max(cell_m(j)/Vc, 0.1);
        K_eff = par.K_total * par.K_back_mult;
        Cd_eff = par.Cd_back;
        h_flow_ox = h_cell_mix(j);
        pure_ox = cell_m_ox(j)/cell_m(j);
        pure_f = cell_m_f(j)/cell_m(j);
    end
    dp = plen_P_ox - p_cell(j);
    diu_ox(j) = dp / (rho_eff * par.L_inj) - (K_eff / (2*par.L_inj)) * u_ox * abs(u_ox);

    % Choked Flow Cap
    if u_ox >= inj_u_choked_ox
        u_ox = inj_u_choked_ox;
        rho_eff = inj_rho_choked_ox;
        if diu_ox(j) > 0
            diu_ox(j) = 0;
        end
    end

    mdot_j_ox = Cd_eff * rho_eff * par.A_inj_ox * u_ox;
    mdot_ox_all(j) = mdot_j_ox;

    sum_mdot_ox = sum_mdot_ox + mdot_j_ox;
    sum_mdotH_ox = sum_mdotH_ox + mdot_j_ox * h_flow_ox;

    % Fuel Inj
    u_f = inj_u_f(j);
    if u_f >= 0
        rho_eff = plen_rho_f; K_eff = par.K_total; Cd_eff = 1.0;
        h_flow_f = plen_h_f; pure_ox_f = 0.0; pure_f_f = 1.0;
    else
        rho_eff = max(cell_m(j)/Vc, 0.1); K_eff = par.K_total * par.K_back_mult; Cd_eff = par.Cd_back;
        h_flow_f = h_cell_mix(j); pure_ox_f = cell_m_ox(j)/cell_m(j); pure_f_f = cell_m_f(j)/cell_m(j);
    end
    dp = plen_P_f - p_cell(j);
    diu_f(j) = dp / (rho_eff * par.L_inj) - (K_eff / (2*par.L_inj)) * u_f * abs(u_f);

    % Choked Flow Cap
    if u_f >= inj_u_choked_f
        u_f = inj_u_choked_f;
        rho_eff = inj_rho_choked_f;
        if diu_f(j) > 0
            diu_f(j) = 0;
        end
    end

    mdot_j_f = Cd_eff * rho_eff * par.A_inj_f * u_f;
    mdot_f_all(j) = mdot_j_f;

    sum_mdot_f = sum_mdot_f + mdot_j_f;
    sum_mdotH_f = sum_mdotH_f + mdot_j_f * h_flow_f;

    dm(j) = mdot_j_ox + mdot_j_f;
    dE(j) = mdot_j_ox * h_flow_ox + mdot_j_f * h_flow_f;
    dm_ox(j) = mdot_j_ox * pure_ox + mdot_j_f * pure_ox_f;
    dm_f(j)  = mdot_j_ox * pure_f  + mdot_j_f * pure_f_f;
end





%% Exhaust dynamics
for j = 1:Ni
    g = g_cell(j);
    if p_cell(j) > par.P_amb
        Pr = par.P_amb / p_cell(j);
        Pcrit_exit = (2/(g+1))^(g/(g-1));
        choke_coeff = (2/(g+1))^((g+1)/(2*(g-1)));

        if Pr <= Pcrit_exit
            mdot_exh = par.Cd_exit * par.A_exit * p_cell(j) * ...
                sqrt(g / (R_mix(j) * cell_T(j))) * choke_coeff;
        else
            rho_j = cell_m(j) / Vc;
            mdot_exh = par.Cd_exit * par.A_exit * sqrt(2 * rho_j * (p_cell(j) - par.P_amb));
        end

        h_exh = h_cell_mix(j);
        dm(j) = dm(j) - mdot_exh;
        dE(j) = dE(j) - mdot_exh * h_exh;
        dm_ox(j) = dm_ox(j) - mdot_exh * (cell_m_ox(j)/cell_m(j));
        dm_f(j)  = dm_f(j)  - mdot_exh * (cell_m_f(j)/cell_m(j));
    end
end





dpm_ox = mdot_sup_ox - sum_mdot_ox;
dpE_ox = mdot_sup_ox * h_sup_ox - sum_mdotH_ox;
dpm_f  = mdot_sup_f - sum_mdot_f;
dpE_f  = mdot_sup_f * h_sup_f - sum_mdotH_f;
end
