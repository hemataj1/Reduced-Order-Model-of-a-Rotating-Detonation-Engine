% Calculate phenomenological heat release (q)
clear; clc;


% Model Parameters (Stoichiometric CH4/O2)
OF_stoich = 4.0;
Y_ox = OF_stoich / (1 + OF_stoich);
Y_f  = 1 / (1 + OF_stoich);
T_fill = 300; % K


% Pre-Detonation State (Reactants at 300 K)
[~, ~, e_ox, ~] = NASA_poly(T_fill, 1);
[~, ~, e_f, ~]  = NASA_poly(T_fill, 2);
e_reactants = Y_ox * e_ox + Y_f * e_f;              % Specific internal energy (J/kg)


% Target Post-Detonation State (Products at CJ Temperature)
T_CJ_target = 4169;                                 % FOUND FROM THE NASA CEA solver[K]
[~, ~, e_products, ~] = NASA_poly(T_CJ_target, 3);



% |Conservation of energy: e_products = e_reactants + q
q_calibrated = e_products - e_reactants


% To avoid solving chemical equilibrium/kinetics, detonation is modelled as an instantaneous heat addition.
% First calculate initial internal energy of the system
% The internal energy of the products is then calculated using the Chapman-Jouget detonation temperature found from the NASA CEA solver (add image to thesis)
