function p_arr = cell_pressure_arr(cell_E, cell_m, cell_m_ox, cell_m_f, cell_T_guess, par)

[cell_T, R_mix] = solve_T(cell_E, cell_m, cell_m_ox, cell_m_f, cell_T_guess);

p_arr = (cell_m .* R_mix .* cell_T) ./ par.V_cell;

end


% Grabs the current array of T calculated in solve_T function. Outputs an array of Pressure in its respective cell at each time step
% pV = mRT
