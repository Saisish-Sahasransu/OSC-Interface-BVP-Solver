function osc_interface_solver()
%% =========================
%% Fourth-Order Orthogonal Spline Collocation Method
%% for Two-Point BVPs with Interface Conditions
%% =========================
%
%   Solves:  (p(x) u')' + k^2 u = f(x)  on [x0, xf]
%
%   with Dirichlet, Neumann, or Robin boundary conditions
%   and continuity/flux-jump interface conditions.
%
%   Reference: Springer, DOI: 10.1007/s41478-022-00466-2

%% =========================
%% User Configuration
%% =========================

example_id   = 1;
spline_order = 'cubic';
error_type   = 'nodal';

%% =========================
%% Main Execution
%% =========================

prob = load_problem(example_id);
run_convergence_study(prob, spline_order, error_type);

end

%% =========================
%% Problem Definition
%% =========================

function prob = load_problem(example_id)

    switch example_id

        case 1
            prob.name   = 'Example 1: Helmholtz with Dirichlet/Neumann BCs';
            prob.x0     = -1;
            prob.xf     = 1;
            prob.num_refinements = 4;
            prob.mesh_sequence   = @(p) 4*2^p;
            prob.num_regions     = 2;
            prob.interface_fracs = [1/2];
            prob.k_vals          = [1, 100];
            prob.p_coeffs        = [1, 1];
            prob.bc_left_type    = 'dirichlet';
            prob.bc_left_coeffs  = [1, 0];
            prob.bc_left_val     = @() 0;
            prob.bc_right_type   = 'neumann';
            prob.bc_right_coeffs = [0, 1];
            prob.bc_right_val    = @() -pi;
            prob.rhs = @(xi, region, k_val, p_coeff) (-pi^2 + k_val) * sin(pi * xi);
            prob.exact_u  = @(x, ~) sin(pi * x);
            prob.exact_du = @(x, ~) pi * cos(pi * x);
            prob.interface_conditions = [];

        case 2
            prob.name   = 'Example 2: Helmholtz with Robin BCs';
            prob.x0     = -1;
            prob.xf     = 1;
            prob.num_refinements = 4;
            prob.mesh_sequence   = @(p) 4*2^p;
            prob.num_regions     = 2;
            prob.interface_fracs = [1/2];
            prob.k_vals          = [1, 100];
            prob.p_coeffs        = [1, 1];
            prob.bc_left_type    = 'robin';
            prob.bc_left_coeffs  = [1, -2];
            prob.bc_left_val     = @() -sin(1)*cos(2) - 2*cos(1)*cos(2) + 4*sin(1)*sin(2);
            prob.bc_right_type   = 'robin';
            prob.bc_right_coeffs = [2, -1];
            prob.bc_right_val    = @() 2*sin(1)*cos(2) - cos(1)*cos(2) + 2*sin(1)*sin(2);
            prob.rhs = @(xi, region, k_val, p_coeff) ...
                (-5 + k_val)*sin(xi)*cos(2*xi) - 4*cos(xi)*sin(2*xi);
            prob.exact_u  = @(x, ~) sin(x) .* cos(2*x);
            prob.exact_du = @(x, ~) cos(x).*cos(2*x) - 2*sin(x).*sin(2*x);
            prob.interface_conditions = [];

        case 3
            prob.name   = 'Example 3: Variable coefficient with one interface';
            prob.x0     = 0;
            prob.xf     = 1;
            prob.num_refinements = 5;
            prob.mesh_sequence   = @(p) 4*2^p;
            prob.num_regions     = 2;
            prob.interface_fracs = [1/2];
            prob.k_vals          = [1, 100];
            prob.p_coeffs        = [2, 4];
            prob.bc_left_type    = 'robin';
            prob.bc_left_coeffs  = [1, 1];
            prob.bc_left_val     = @() 2;
            prob.bc_right_type   = 'robin';
            prob.bc_right_coeffs = [1, 1];
            prob.bc_right_val    = @() cos(1) - sin(1);
            prob.rhs = @(xi, region, k_val, p_coeff) rhs_example3(xi, region, k_val, p_coeff);
            prob.exact_u  = @(x, region) exact_u_example3(x, region);
            prob.exact_du = @(x, region) exact_du_example3(x, region);
            prob.interface_conditions = struct( ...
                'u_jump',    @() cos(0.5) - sin(1), ...
                'flux_jump', @() -4*sin(0.5) - 4*cos(1));

        case 4
            prob.name   = 'Example 4: Three-region problem with two interfaces';
            prob.x0     = 0;
            prob.xf     = 1;
            prob.num_refinements = 6;
            prob.mesh_sequence   = @(p) 10*2^(p-1);
            prob.num_regions     = 3;
            prob.interface_fracs = [1/5, 3/5];
            prob.k_vals          = [100, 100, 100];
            prob.p_coeffs        = [1, 2, 3];
            prob.bc_left_type    = 'robin';
            prob.bc_left_coeffs  = [1, 1];
            prob.bc_left_val     = @() 1;
            prob.bc_right_type   = 'robin';
            prob.bc_right_coeffs = [1, 1];
            prob.bc_right_val    = @() cos(1) - sin(1);
            prob.rhs = @(xi, region, k_val, p_coeff) rhs_example4(xi, region, k_val, p_coeff);
            prob.exact_u  = @(x, region) exact_u_example4(x, region);
            prob.exact_du = @(x, region) exact_du_example4(x, region);
            prob.interface_conditions = struct( ...
                'u_jump',    @(idx) interface_u_example4(idx), ...
                'flux_jump', @(idx) interface_flux_example4(idx));

        otherwise
            error('Invalid example_id. Choose 1, 2, 3, or 4.');
    end
end

%% =========================
%% Convergence Study Driver
%% =========================

function run_convergence_study(prob, spline_order, error_type)

    fprintf('\n========================================\n');
    fprintf(' %s\n', prob.name);
    fprintf(' Spline order : %s\n', spline_order);
    fprintf(' Error type   : %s\n', error_type);
    fprintf('========================================\n\n');

    num_ref = prob.num_refinements;
    h_vec     = zeros(1, num_ref);
    err_u     = zeros(1, num_ref);
    err_du    = zeros(1, num_ref);
    err_L2    = zeros(1, num_ref);
    err_H1    = zeros(1, num_ref);

    for p = 1:num_ref
        Np = prob.mesh_sequence(p);
        hp = (prob.xf - prob.x0) / Np;
        h_vec(p) = hp;

        [mesh_nodes, colloc_pts, colloc_wts] = generate_mesh( ...
            prob.x0, prob.xf, Np, hp, spline_order);

        region_map = assign_regions(prob, Np);

        [A, rhs_vec] = assemble_system( ...
            prob, Np, hp, mesh_nodes, colloc_pts, colloc_wts, ...
            spline_order, region_map);

        sol = A \ rhs_vec;

        switch error_type
            case 'nodal'
                [err_u(p), err_du(p)] = compute_nodal_error( ...
                    prob, sol, mesh_nodes, Np, spline_order, region_map);
                fprintf('p=%d  N=%4d  h=%.4e  ||e_u||_inf=%.4e  ||e_du||_inf=%.4e\n', ...
                    p, Np, hp, err_u(p), err_du(p));

            case 'interior'
                err_u(p) = compute_interior_error( ...
                    prob, sol, mesh_nodes, Np, hp, spline_order, region_map);
                fprintf('p=%d  N=%4d  h=%.4e  ||e_u||_inf(interior)=%.4e\n', ...
                    p, Np, hp, err_u(p));

            case 'norms'
                [err_u(p), err_du(p), err_L2(p), err_H1(p)] = ...
                    compute_norm_errors( ...
                    prob, sol, mesh_nodes, Np, hp, spline_order, region_map);
                fprintf('p=%d  N=%4d  h=%.4e  ||e_u||=%.4e  ||e_du||=%.4e  L2=%.4e  H1=%.4e\n', ...
                    p, Np, hp, err_u(p), err_du(p), err_L2(p), err_H1(p));
        end
    end

    fprintf('\n--- Convergence Orders ---\n');
    compute_convergence_orders(h_vec, err_u, 'u');
    if strcmp(error_type, 'nodal') || strcmp(error_type, 'norms')
        compute_convergence_orders(h_vec, err_du, 'du');
    end
    if strcmp(error_type, 'norms')
        compute_convergence_orders(h_vec, err_L2, 'L2');
        compute_convergence_orders(h_vec, err_H1, 'H1');
    end

    generate_plots(prob, sol, mesh_nodes, h_vec, err_u, ...
        spline_order, region_map);
end

%% =========================
%% Mesh Generation
%% =========================

function [x, xi, gauss_wts] = generate_mesh(x0, xf, N, h, spline_order)

    x = zeros(1, N+1);
    for j = 1:N+1
        x(j) = x0 + (j-1)*h;
    end

    switch spline_order
        case 'cubic'
            num_pts = 2;
            g1 = -1/sqrt(3);
            g2 =  1/sqrt(3);
            gauss_wts = [g1, g2];
            xi = zeros(1, 2*N);
            xi(1) = x0 + 0.5*(1 + g1)*h;
            xi(2) = x0 + 0.5*(1 + g2)*h;
            for j = 2:N
                xi(2*j-1) = x(j) + 0.5*(1 + g1)*h;
                xi(2*j)   = x(j) + 0.5*(1 + g2)*h;
            end

        case 'quartic'
            num_pts = 3;
            g1 = -sqrt(3/5);
            g2 = 0;
            g3 = sqrt(3/5);
            gauss_wts = [g1, g2, g3];
            xi = zeros(1, 3*N);
            xi(1) = x0 + 0.5*(1 + g1)*h;
            xi(2) = x0 + 0.5*(1 + g2)*h;
            xi(3) = x0 + 0.5*(1 + g3)*h;
            for j = 2:N
                xi(3*j-2) = x(j) + 0.5*(1 + g1)*h;
                xi(3*j-1) = x(j) + 0.5*(1 + g2)*h;
                xi(3*j)   = x(j) + 0.5*(1 + g3)*h;
            end

        otherwise
            error('spline_order must be ''cubic'' or ''quartic''.');
    end
end

%% =========================
%% Region Assignment
%% =========================

function region_map = assign_regions(prob, N)

    region_map = ones(1, N);
    boundaries = prob.interface_fracs;

    for j = 1:N
        frac = (j - 0.5) / N;
        assigned = 1;
        for r = 1:length(boundaries)
            if frac > boundaries(r)
                assigned = r + 1;
            end
        end
        region_map(j) = assigned;
    end
end

%% =========================
%% System Assembly
%% =========================

function [A, rhs_vec] = assemble_system(prob, N, h, x, xi, gauss_wts, ...
    spline_order, region_map)

    switch spline_order
        case 'cubic'
            [A, rhs_vec] = assemble_cubic(prob, N, h, x, xi, gauss_wts, region_map);
        case 'quartic'
            [A, rhs_vec] = assemble_quartic(prob, N, h, x, xi, gauss_wts, region_map);
    end
end

%% =========================
%% Cubic Spline Assembly (r = 3)
%% =========================

function [A, rhs_vec] = assemble_cubic(prob, N, h, x, xi, gauss_wts, region_map)

    ndof = 4*N + 2;
    A = zeros(ndof);
    rhs_vec = zeros(ndof, 1);

    a_loc = 0.5*h*(1 + gauss_wts(1));
    b_loc = 0.5*h*(1 + gauss_wts(2));

    apply_bc_left_cubic(A, rhs_vec, prob);

    apply_bc_right_cubic(A, rhs_vec, prob, ndof);

    for j = 1:N
        region = region_map(j);
        k_val  = prob.k_vals(region);
        p_val  = prob.p_coeffs(region);

        row1 = 4*j - 2;
        row2 = 4*j - 1;
        col_base = 4*j - 3;

        A(row1, col_base)   = k_val;
        A(row1, col_base+1) = a_loc * k_val;
        A(row1, col_base+2) = 2*p_val + k_val * a_loc^2;
        A(row1, col_base+3) = 6*a_loc*p_val + k_val * a_loc^3;

        A(row2, col_base)   = k_val;
        A(row2, col_base+1) = b_loc * k_val;
        A(row2, col_base+2) = 2*p_val + k_val * b_loc^2;
        A(row2, col_base+3) = 6*b_loc*p_val + k_val * b_loc^3;

        rhs_vec(row1) = prob.rhs(xi(2*j-1), region, k_val, p_val);
        rhs_vec(row2) = prob.rhs(xi(2*j),   region, k_val, p_val);

        if j < N
            row_cont  = 4*j;
            row_deriv = 4*j + 1;

            A(row_cont, col_base)   = -1;
            A(row_cont, col_base+1) = -h;
            A(row_cont, col_base+2) = -h^2;
            A(row_cont, col_base+3) = -h^3;
            A(row_cont, col_base+4) = 1;

            A(row_deriv, col_base)   = 0;
            A(row_deriv, col_base+1) = -1;
            A(row_deriv, col_base+2) = -2*h;
            A(row_deriv, col_base+3) = -3*h^2;
            A(row_deriv, col_base+5) = 1;

            rhs_vec(row_cont)  = 0;
            rhs_vec(row_deriv) = 0;
        end
    end

    apply_interface_cubic(A, rhs_vec, prob, N, h, region_map);
end

%% =========================
%% Quartic Spline Assembly (r = 4)
%% =========================

function [A, rhs_vec] = assemble_quartic(prob, N, h, x, xi, gauss_wts, region_map)

    ndof = 5*N + 2;
    A = zeros(ndof);
    rhs_vec = zeros(ndof, 1);

    a_loc = 0.5*h*(1 + gauss_wts(1));
    b_loc = 0.5*h*(1 + gauss_wts(2));
    c_loc = 0.5*h*(1 + gauss_wts(3));

    apply_bc_left_quartic(A, rhs_vec, prob);

    apply_bc_right_quartic(A, rhs_vec, prob, ndof);

    for j = 1:N
        region = region_map(j);
        k_val  = prob.k_vals(region);
        p_val  = prob.p_coeffs(region);

        row1 = 5*j - 3;
        row2 = 5*j - 2;
        row3 = 5*j - 1;
        col_base = 5*j - 4;

        A(row1, col_base)   = k_val;
        A(row1, col_base+1) = a_loc * k_val;
        A(row1, col_base+2) = 2*p_val + k_val * a_loc^2;
        A(row1, col_base+3) = 6*a_loc*p_val + k_val * a_loc^3;
        A(row1, col_base+4) = k_val * a_loc^4 + 12 * a_loc^2 * p_val;

        A(row2, col_base)   = k_val;
        A(row2, col_base+1) = b_loc * k_val;
        A(row2, col_base+2) = 2*p_val + k_val * b_loc^2;
        A(row2, col_base+3) = 6*b_loc*p_val + k_val * b_loc^3;
        A(row2, col_base+4) = k_val * b_loc^4 + 12 * b_loc^2 * p_val;

        A(row3, col_base)   = k_val;
        A(row3, col_base+1) = c_loc * k_val;
        A(row3, col_base+2) = 2*p_val + k_val * c_loc^2;
        A(row3, col_base+3) = 6*c_loc*p_val + k_val * c_loc^3;
        A(row3, col_base+4) = k_val * c_loc^4 + 12 * c_loc^2 * p_val;

        rhs_vec(row1) = prob.rhs(xi(3*j-2), region, k_val, p_val);
        rhs_vec(row2) = prob.rhs(xi(3*j-1), region, k_val, p_val);
        rhs_vec(row3) = prob.rhs(xi(3*j),   region, k_val, p_val);

        if j < N
            row_cont  = 5*j;
            row_deriv = 5*j + 1;

            A(row_cont, col_base)   = -1;
            A(row_cont, col_base+1) = -h;
            A(row_cont, col_base+2) = -h^2;
            A(row_cont, col_base+3) = -h^3;
            A(row_cont, col_base+4) = -h^4;
            A(row_cont, col_base+5) = 1;

            A(row_deriv, col_base)   = 0;
            A(row_deriv, col_base+1) = -1;
            A(row_deriv, col_base+2) = -2*h;
            A(row_deriv, col_base+3) = -3*h^2;
            A(row_deriv, col_base+4) = -4*h^3;
            A(row_deriv, col_base+6) = 1;

            rhs_vec(row_cont)  = 0;
            rhs_vec(row_deriv) = 0;
        end
    end

    apply_interface_quartic(A, rhs_vec, prob, N, h, region_map);
end

%% =========================
%% Boundary Conditions (Cubic)
%% =========================

function apply_bc_left_cubic(A, rhs_vec, prob)
    c = prob.bc_left_coeffs;
    A(1, 1) = c(1);
    A(1, 2) = c(2);
    rhs_vec(1) = prob.bc_left_val();
end

function apply_bc_right_cubic(A, rhs_vec, prob, ndof)
    c = prob.bc_right_coeffs;
    A(ndof, ndof-1) = c(1);
    A(ndof, ndof)   = c(2);
    rhs_vec(ndof) = prob.bc_right_val();
end

%% =========================
%% Boundary Conditions (Quartic)
%% =========================

function apply_bc_left_quartic(A, rhs_vec, prob)
    c = prob.bc_left_coeffs;
    A(1, 1) = c(1);
    A(1, 2) = c(2);
    rhs_vec(1) = prob.bc_left_val();
end

function apply_bc_right_quartic(A, rhs_vec, prob, ndof)
    c = prob.bc_right_coeffs;
    A(ndof, ndof-1) = c(1);
    A(ndof, ndof)   = c(2);
    rhs_vec(ndof) = prob.bc_right_val();
end

%% =========================
%% Interface Conditions (Cubic)
%% =========================

function apply_interface_cubic(A, rhs_vec, prob, N, h, region_map)

    if isempty(prob.interface_conditions)
        return;
    end

    interface_fracs = prob.interface_fracs;
    for idx = 1:length(interface_fracs)
        j_iface = round(interface_fracs(idx) * N);

        row_deriv = 4*j_iface + 1;
        col_base  = 4*j_iface - 3;

        p_left  = prob.p_coeffs(idx);
        p_right = prob.p_coeffs(idx + 1);

        A(row_deriv, col_base)   = 0;
        A(row_deriv, col_base+1) = -p_left;
        A(row_deriv, col_base+2) = -2*p_left*h;
        A(row_deriv, col_base+3) = -3*p_left*h^2;
        A(row_deriv, col_base+5) = p_right;

        row_cont = 4*j_iface;

        if prob.num_regions == 3
            if idx == 1
                rhs_vec(row_cont)  = prob.interface_conditions.u_jump(1);
                rhs_vec(row_deriv) = prob.interface_conditions.flux_jump(1);
            else
                rhs_vec(row_cont)  = prob.interface_conditions.u_jump(2);
                rhs_vec(row_deriv) = prob.interface_conditions.flux_jump(2);
            end
        else
            rhs_vec(row_cont)  = prob.interface_conditions.u_jump();
            rhs_vec(row_deriv) = prob.interface_conditions.flux_jump();
        end
    end
end

%% =========================
%% Interface Conditions (Quartic)
%% =========================

function apply_interface_quartic(A, rhs_vec, prob, N, h, region_map)

    if isempty(prob.interface_conditions)
        return;
    end

    interface_fracs = prob.interface_fracs;
    for idx = 1:length(interface_fracs)
        j_iface = round(interface_fracs(idx) * N);

        row_deriv = 5*j_iface + 1;
        col_base  = 5*j_iface - 4;

        p_left  = prob.p_coeffs(idx);
        p_right = prob.p_coeffs(idx + 1);

        A(row_deriv, col_base)   = 0;
        A(row_deriv, col_base+1) = -p_left;
        A(row_deriv, col_base+2) = -2*p_left*h;
        A(row_deriv, col_base+3) = -3*p_left*h^2;
        A(row_deriv, col_base+4) = -4*p_left*h^3;
        A(row_deriv, col_base+6) = p_right;

        row_cont = 5*j_iface;

        if prob.num_regions == 3
            if idx == 1
                rhs_vec(row_cont)  = prob.interface_conditions.u_jump(1);
                rhs_vec(row_deriv) = prob.interface_conditions.flux_jump(1);
            else
                rhs_vec(row_cont)  = prob.interface_conditions.u_jump(2);
                rhs_vec(row_deriv) = prob.interface_conditions.flux_jump(2);
            end
        else
            rhs_vec(row_cont)  = prob.interface_conditions.u_jump();
            rhs_vec(row_deriv) = prob.interface_conditions.flux_jump();
        end
    end
end

%% =========================
%% Error Analysis: Nodal
%% =========================

function [err_u, err_du] = compute_nodal_error(prob, sol, x, N, spline_order, region_map)

    exact_u_vec  = zeros(1, N+1);
    exact_du_vec = zeros(1, N+1);
    num_u_vec    = zeros(1, N+1);
    num_du_vec   = zeros(1, N+1);

    switch spline_order
        case 'cubic'
            stride = 4;
        case 'quartic'
            stride = 5;
    end

    for j = 1:N+1
        if j == 1
            region = region_map(1);
        elseif j == N+1
            region = region_map(N);
        else
            region = region_map(j);
        end

        num_u_vec(j)  = sol(stride*(j-1) + 1);
        num_du_vec(j) = sol(stride*(j-1) + 2);

        exact_u_vec(j)  = prob.exact_u(x(j), region);
        exact_du_vec(j) = prob.exact_du(x(j), region);
    end

    err_u  = max(abs(exact_u_vec  - num_u_vec));
    err_du = max(abs(exact_du_vec - num_du_vec));
end

%% =========================
%% Error Analysis: Interior Points
%% =========================

function err_u = compute_interior_error(prob, sol, x, N, h, spline_order, region_map)

    num_eval = 10;
    P = zeros(1, num_eval);
    for m = 1:num_eval
        P(m) = m * h / 11;
    end

    switch spline_order
        case 'cubic'
            stride = 4;
            U_num = zeros(num_eval, N);
            for m = 1:num_eval
                for k = 1:N
                    idx = stride*(k-1) + 1;
                    U_num(m, k) = sol(idx) + sol(idx+1)*P(m) + ...
                        sol(idx+2)*P(m)^2 + sol(idx+3)*P(m)^3;
                end
            end

        case 'quartic'
            stride = 5;
            U_num = zeros(num_eval, N);
            for m = 1:num_eval
                for k = 1:N
                    idx = stride*(k-1) + 1;
                    U_num(m, k) = sol(idx) + sol(idx+1)*P(m) + ...
                        sol(idx+2)*P(m)^2 + sol(idx+3)*P(m)^3 + ...
                        sol(idx+4)*P(m)^4;
                end
            end
    end

    U_exact = zeros(num_eval, N);
    for m = 1:num_eval
        for k = 1:N
            region = region_map(k);
            U_exact(m, k) = prob.exact_u(x(k) + P(m), region);
        end
    end

    Z_num   = reshape(U_num',   [], 1);
    Z_exact = reshape(U_exact', [], 1);

    err_u = max(abs(Z_num - Z_exact));
end

%% =========================
%% Error Analysis: L2 and H1 Norms
%% =========================

function [err_u, err_du, err_L2, err_H1] = compute_norm_errors( ...
    prob, sol, x, N, h, spline_order, region_map)

    [err_u, err_du] = compute_nodal_error(prob, sol, x, N, spline_order, region_map);

    g1 = -sqrt(3/5);
    g2 = 0;
    g3 = sqrt(3/5);
    c_eval = [0.5*(1+g1)*h, 0.5*(1+g2)*h, 0.5*(1+g3)*h];

    switch spline_order
        case 'cubic'
            stride = 4;
            U_num  = zeros(3, N);
            dU_num = zeros(3, N);
            for kk = 1:3
                for j = 1:N
                    idx = stride*(j-1) + 1;
                    U_num(kk, j)  = sol(idx) + sol(idx+1)*c_eval(kk) + ...
                        sol(idx+2)*c_eval(kk)^2 + sol(idx+3)*c_eval(kk)^3;
                    dU_num(kk, j) = sol(idx+1) + 2*sol(idx+2)*c_eval(kk) + ...
                        3*sol(idx+3)*c_eval(kk)^2;
                end
            end

        case 'quartic'
            stride = 5;
            U_num  = zeros(3, N);
            dU_num = zeros(3, N);
            for kk = 1:3
                for j = 1:N
                    idx = stride*(j-1) + 1;
                    U_num(kk, j)  = sol(idx) + sol(idx+1)*c_eval(kk) + ...
                        sol(idx+2)*c_eval(kk)^2 + sol(idx+3)*c_eval(kk)^3 + ...
                        sol(idx+4)*c_eval(kk)^4;
                    dU_num(kk, j) = sol(idx+1) + 2*sol(idx+2)*c_eval(kk) + ...
                        3*sol(idx+3)*c_eval(kk)^2 + 4*sol(idx+4)*c_eval(kk)^3;
                end
            end
    end

    U_exact  = zeros(3, N);
    dU_exact = zeros(3, N);
    for kk = 1:3
        for j = 1:N
            region = region_map(j);
            U_exact(kk, j)  = prob.exact_u(x(j) + c_eval(kk), region);
            dU_exact(kk, j) = prob.exact_du(x(j) + c_eval(kk), region);
        end
    end

    sum_H1 = 0;
    sum_L2 = 0;
    for j = 1:3*N
        diff_u  = U_num(j) - U_exact(j);
        diff_du = dU_num(j) - dU_exact(j);
        sum_H1 = sum_H1 + diff_u^2 + diff_du^2;
        sum_L2 = sum_L2 + diff_u^2;
    end

    err_L2 = sqrt(h * sum_L2);
    err_H1 = sqrt(h * sum_H1);
end

%% =========================
%% Convergence Order Computation
%% =========================

function compute_convergence_orders(h_vec, err_vec, label)
    n = length(h_vec);
    for j = 1:n-1
        if err_vec(j) > 0 && err_vec(j+1) > 0
            order = log(err_vec(j) / err_vec(j+1)) / log(h_vec(j) / h_vec(j+1));
            fprintf('  Order(%s) [%d->%d] = %.4f\n', label, j, j+1, order);
        end
    end
end

%% =========================
%% Visualization
%% =========================

function generate_plots(prob, sol, x, h_vec, err_u, spline_order, region_map)

    N = length(x) - 1;

    switch spline_order
        case 'cubic'
            stride = 4;
        case 'quartic'
            stride = 5;
    end

    num_sol  = zeros(1, N+1);
    exact_sol = zeros(1, N+1);
    for j = 1:N+1
        if j == 1
            region = region_map(1);
        elseif j == N+1
            region = region_map(N);
        else
            region = region_map(j);
        end
        num_sol(j)  = sol(stride*(j-1) + 1);
        exact_sol(j) = prob.exact_u(x(j), region);
    end

    figure('Name', 'Convergence Analysis', 'NumberTitle', 'off');
    plot(log(h_vec), log(err_u), 'b-*', 'LineWidth', 1.5, 'MarkerSize', 8);
    xlabel('log(h)', 'FontSize', 12);
    ylabel('log(||e||_\infty)', 'FontSize', 12);
    title('Convergence Rate', 'FontSize', 14);
    grid on;

    figure('Name', 'Solution Comparison', 'NumberTitle', 'off');
    plot(x, exact_sol, 'b-', 'LineWidth', 2, 'DisplayName', 'Exact'); hold on;
    plot(x, num_sol, 'ro', 'MarkerSize', 4, 'DisplayName', 'Numerical');
    xlabel('x', 'FontSize', 12);
    ylabel('u(x)', 'FontSize', 12);
    title('Exact vs Numerical Solution', 'FontSize', 14);
    legend('Location', 'best', 'FontSize', 10);
    grid on;

    figure('Name', 'Pointwise Error', 'NumberTitle', 'off');
    plot(x, abs(exact_sol - num_sol), 'r-', 'LineWidth', 1.5);
    xlabel('x', 'FontSize', 12);
    ylabel('|u_{exact} - u_{num}|', 'FontSize', 12);
    title('Pointwise Error Distribution', 'FontSize', 14);
    grid on;
end

%% =========================
%% Right-Hand Side Functions
%% =========================

function val = rhs_example3(xi, region, k_val, p_coeff)
    if region == 1
        val = (-4*p_coeff + k_val) * sin(2*xi);
    else
        val = (-p_coeff + k_val) * cos(xi);
    end
end

function val = rhs_example4(xi, region, k_val, p_coeff)
    switch region
        case 1
            val = (k_val - p_coeff) * sin(xi);
        case 2
            val = (-2*p_coeff + 4*p_coeff*xi^2 + k_val) * exp(-xi^2);
        case 3
            val = (k_val - p_coeff) * cos(xi);
    end
end

%% =========================
%% Exact Solution Functions
%% =========================

function val = exact_u_example3(x, region)
    if region == 1
        val = sin(2*x);
    else
        val = cos(x);
    end
end

function val = exact_du_example3(x, region)
    if region == 1
        val = 2*cos(2*x);
    else
        val = -sin(x);
    end
end

function val = exact_u_example4(x, region)
    switch region
        case 1
            val = sin(x);
        case 2
            val = exp(-x^2);
        case 3
            val = cos(x);
    end
end

function val = exact_du_example4(x, region)
    switch region
        case 1
            val = cos(x);
        case 2
            val = -2*x * exp(-x^2);
        case 3
            val = -sin(x);
    end
end

%% =========================
%% Interface Jump Functions (Example 4)
%% =========================

function val = interface_u_example4(idx)
    switch idx
        case 1
            val = exp(-1/25) - sin(1/5);
        case 2
            val = cos(3/5) - exp(-9/25);
    end
end

function val = interface_flux_example4(idx)
    P1 = 1; P2 = 2; P3 = 3;
    switch idx
        case 1
            val = -2*0.2*exp(-0.04)*P2 - P1*cos(0.2);
        case 2
            val = P3*(-sin(0.6)) + 2*0.6*exp(-0.36)*P2;
    end
end
