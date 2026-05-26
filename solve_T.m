function [T_out, R_mix, cp_mix, h_mix] = solve_T(E_target, m, m_ox, m_f, T_guess)

T = max(T_guess, 200);           % 200K used as a safety net so that the NASA_poly does not blow
m_pr = max(m - m_ox - m_f, 0);


% Newton-Raphson Solver
for iter = 1:15                  % Limit iterations to 15, stop and move to next cell if converged
    [cp_ox, h_ox, e_ox, R_ox] = NASA_poly(T, 1);
    [cp_f,  h_f,  e_f,  R_f]  = NASA_poly(T, 2);
    [cp_pr, h_pr, e_pr, R_pr] = NASA_poly(T, 3);



    E_err = ((m_ox.*e_ox) + (m_f.*e_f) + (m_pr.*e_pr)) - E_target;
    if max(abs(E_err)) < 1e-3 * max(abs(E_target))
        break;
    end


    cv_tot = (m_ox.*(cp_ox - R_ox)) + (m_f.*(cp_f - R_f)) + (m_pr.*(cp_pr - R_pr));
    T = T - E_err ./ cv_tot;
    T = max(T, 200);
    T = min(T, 6000); % Safety ceiling to prevent infinite temperatures when mass hits numerical floor

end

T_out = T;
R_mix  = (m_ox.*R_ox + m_f.*R_f + m_pr.*R_pr) ./ m;
cp_mix = (m_ox.*cp_ox + m_f.*cp_f + m_pr.*cp_pr) ./ m;
h_mix  = (m_ox.*h_ox + m_f.*h_f + m_pr.*h_pr) ./ m;

end


% Uses the NASA polynomials to approximate Temperature using the current mass and SENSIBLE internal energy in each cell.
% NASA polynomials are 4th and 5th order polynomials - cannot be solved algebraically.

% AT CONSTANT VOLUME (ISOCHORIC): THE DERIVATIVE OF SENSIBLE INTERNAL ENERGY IS EQUAL TO Cv

