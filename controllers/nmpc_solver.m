function ocp_solver = nmpc_solver(model, cfg)

    ocp = AcadosOcp();
    ocp.model = model;
    
    nx = model.x.rows();
    nu = model.u.rows();

    % cost function "NONLINEAR_LS"
    ocp.cost.cost_type_0 = 'NONLINEAR_LS'; % initial cost (step 0)
    ocp.cost.cost_type   = 'NONLINEAR_LS'; % process cost (step 1 to N-1)
    ocp.cost.cost_type_e = 'NONLINEAR_LS'; % cost at the end (step N)

    ocp.model.cost_y_expr_0 = vertcat(model.x, model.u);
    ocp.model.cost_y_expr   = vertcat(model.x, model.u);
    ocp.model.cost_y_expr_e = vertcat(model.x);

    ocp.cost.W_0 = blkdiag(cfg.W_x, cfg.W_u);
    ocp.cost.W   = blkdiag(cfg.W_x, cfg.W_u);
    ocp.cost.W_e = cfg.W_x;

    ocp.cost.yref_0 = zeros(nx + nu, 1); % zeros(rows, columns)
    ocp.cost.yref   = zeros(nx + nu, 1);
    ocp.cost.yref_e = zeros(nx, 1);

    % contraints
    ocp.constraints.x0    = cfg.x0;
    ocp.constraints.idxbu = 0:(nu - 1); % which input is constrained
    ocp.constraints.lbu   = cfg.u_min; % lower bound of input
    ocp.constraints.ubu   = cfg.u_max; % upper bound of input

    ocp.solver_options.N_horizon       = cfg.N;                      % number of prediction steps
    ocp.solver_options.tf              = cfg.N * cfg.dt;             % total prediction horizon [s]
    ocp.solver_options.integrator_type = 'ERK';                      % explicit integrator (default)
    %ocp.solver_options.nlp_solver_type = 'SQP_RTI';                  % real-time iteration mode (default)
    %ocp.solver_options.qp_solver       = 'PARTIAL_CONDENSING_HPIPM'; % fast HPIPM QP solver (default)
    %ocp.solver_options.hessian_approx  = 'GAUSS_NEWTON';             % Hessian approx for LS cost (default)
    ocp.solver_options.nlp_solver_type  = 'SQP';
    ocp.solver_options.nlp_solver_max_iter = 50;                     % max iteration limit
    ocp.solver_options.nlp_solver_tol_stat = 1e-6;                   % residual of lagrange equation //grad(J+lambda*C) = 0
    ocp.solver_options.nlp_solver_tol_eq = 1e-6;                     % how close is the linear value to the original function
    ocp.solver_options.nlp_solver_tol_ineq = 1e-6;                   % % max violation of C(x,u) <= 0 (e.g. |u| <= 80)
    ocp.solver_options.nlp_solver_tol_comp = 1e-6;                   % residual of lambda*C = 0
    ocp.solver_options.levenberg_marquardt = 1e-2;                   % -b/a, prevent a huge step and control the pace

    ocp.code_gen_options.code_export_directory = fullfile(pwd, 'acados_gen', 'ocp'); % output folder for OCP codegen
    % trigger solver
    ocp_solver = AcadosOcpSolver(ocp);

end