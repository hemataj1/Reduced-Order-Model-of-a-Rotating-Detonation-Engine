% CHAPMAN-JOUGUET DETONATION

function [cell_E, cell_T, cell_m_ox, cell_m_f] = apply_detonation(ic, cell_E, cell_T, cell_m_ox, cell_m_f, par)

m_ox = cell_m_ox(ic);
m_f  = cell_m_f(ic);
E    = cell_E(ic);


%Tolerence applying detonation. If too low, skip the cell
if (m_ox + m_f) < 1e-9
    return;
end



% Calculate reacted mass based on the limiting reactant
m_r_f  = min(m_f, (m_ox / par.OF_stoich));
m_r_ox = m_r_f * par.OF_stoich;


% Tolerence on total REACTING mass.
if (m_r_f + m_r_ox) < 1e-9
    return;
end

E_new = E + par.q * (m_r_f + m_r_ox);

% Overwrite current cell with post-detonation values
cell_E(ic)    = E_new;
cell_T(ic)    = 4169;                   % Initiates N-R solver in solve_T
cell_m_ox(ic) = max(0, m_ox - m_r_ox);
cell_m_f(ic)  = max(0, m_f - m_r_f);
end
