function [cp, h, e, R] = NASA_poly(T, spec)

R_u = 8314.46;      % Gas constant [J/kmol*K]

if spec == 3
    % Stoichiometric Product Mixture (CO2 and H2O)
    [cp1, h1, e1, R1] = NASA_poly(T, 4);
    [cp2, h2, e2, R2] = NASA_poly(T, 5);
    cp = 0.5498*cp1 + 0.4502*cp2;       % Mass-weighted averages of burned products (CO2 and H2O) used for coefficients
    h  = 0.5498*h1  + 0.4502*h2;
    e  = 0.5498*e1  + 0.4502*e2;
    R  = 0.5498*R1  + 0.4502*R2;
    return;
end



% Coefficients for NASA polynomials, each CHEMICAL SPECIES a6=0.
if spec == 1      % O2
    MW = 32.00;
    a_hi = [3.28253784, 1.48308754e-3, -7.57966669e-7, 2.09470555e-10, -2.16717794e-14, 0, 5.45323129];
    a_lo = [3.78245636, -2.99673416e-3, 9.84730201e-6, -9.68129509e-9, 3.24372837e-12, 0, 3.65767573];
elseif spec == 2  % CH4
    MW = 16.04;
    a_hi = [0.074851495, 0.0133909467, -5.73285809e-6, 1.22292535e-9, -1.01815230e-13, 0, 18.4373180];
    a_lo = [5.14987613, -1.36709788e-2, 4.91800599e-5, -4.84743026e-8, 1.66693956e-11, 0, -4.64130376];
elseif spec == 4  % CO2
    MW = 44.01;
    a_hi = [3.85746029, 4.41437026e-3, -2.21481404e-6, 5.23490188e-10, -4.72084164e-14, 0, 2.27163806];
    a_lo = [2.35677352, 8.98459677e-3, -7.12356269e-6, 2.45919022e-9, -1.43699548e-13, 0, 9.90105222];
elseif spec == 5  % H2O
    MW = 18.015;
    a_hi = [3.03399249, 2.17691804e-3, -1.64072518e-6, 5.70611766e-10, -7.46672323e-14, 0, 4.96677010];
    a_lo = [4.19864056, -2.03643410e-3, 6.52040211e-6, -5.48797062e-9, 1.77197817e-12, 0, -0.849032208];
end


R  = R_u / MW;   % Specific gas constant [J/kg-K]
cp = zeros(size(T));
h  = zeros(size(T));

idx_hi = (T >= 1000);
idx_lo = (T < 1000);


if any(idx_hi)
    t = T(idx_hi);
    cp(idx_hi) = R .* (a_hi(1) + a_hi(2).*t + a_hi(3).*t.^2 + a_hi(4).*t.^3 + a_hi(5).*t.^4);
    h(idx_hi)  = R .* t .* (a_hi(1) + a_hi(2).*t./2 + a_hi(3).*t.^2./3 + a_hi(4).*t.^3./4 + a_hi(5).*t.^4./5 + a_hi(6)./t);
end


if any(idx_lo)
    t = T(idx_lo);
    cp(idx_lo) = R .* (a_lo(1) + a_lo(2).*t + a_lo(3).*t.^2 + a_lo(4).*t.^3 + a_lo(5).*t.^4);
    h(idx_lo)  = R .* t .* (a_lo(1) + a_lo(2).*t./2 + a_lo(3).*t.^2./3 + a_lo(4).*t.^3./4 + a_lo(5).*t.^4./5 + a_lo(6)./t);
end



e = h - R .* T; % Specific Internal Energy [J/kg]#


end


% Gas is assumed to be thermally perfect -> Cp is therefore a function of T. Cp needs to be calculated at each time step using the current Temperature.
% The NASA 7-coefficient polynomials accurately predict thermodynamic properties of gases from 300K to 6000K
% a6 (6th coefficient) is ignored

% COEFFICIENTS ARE SOURCED FROM: GRI-MECH 3.0 dataset
% http://combustion.berkeley.edu/gri-mech/version30/files30/thermo30.dat