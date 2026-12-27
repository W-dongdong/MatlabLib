clear all; close all; clc;
addpath('models'); % find our define function in these subfolder
addpath('controllers');
%% initial state of pemdulum
x      = 0;
dx     = 0;
alpha  = 0.8;   % in rad
dalpha = 0;

%% Fill cfg struct and build NMPC solver
model = pendulum_model();

cfg.N     = 40;                         % number of predict steps
cfg.dt    = 0.02;                       % time of each step in second
cfg.W_x   = diag([100, 1, 1000, 10]);   % state weight matrix Q for [x, dx, alpha, dalpha]
cfg.W_u   = 1e-1;                       % input weight R
cfg.u_min = -80;                        % lower bound on input force [N]
cfg.u_max = 80;                         % upper bound on input force [N]
cfg.x0    = [x; dx; alpha; dalpha];     % initial state

ocp_solver = nmpc_solver(model, cfg);

%% Build physical simulation
sim = AcadosSim();
sim.model = model;
sim.solver_options.Tsim = 0.02;
sim.solver_options.num_steps = 20;
sim.solver_options.integrator_type = 'ERK';

sim.code_gen_options.code_export_directory = fullfile(pwd, 'acados_gen', 'sim'); % output folder for Sim codegen
sim_solver = AcadosSimSolver(sim);

%% Closed-loop simulation
N_sim = 300;    % total step = 150 * 0.02s = 3s
nx = length(cfg.x0);    % state dimension
nu = length(cfg.u_min); % input dimension

% data record
x_history  = zeros(nx, N_sim + 1);
u_history  = zeros(nu, N_sim);
t_sol      = zeros(N_sim, 1);       % time cost of nmpc solver for single time
t_lin      = zeros(N_sim, 1);       % time cost of linearization [s]
t_sim      = zeros(N_sim, 1);       % internal integrator time [s]
t_QP       = zeros(N_sim, 1);       % time cost of QP solver
t_wall     = zeros(N_sim, 1);       % MATLAB tic/toc wall-clock time [s]
status_log = zeros(N_sim, 1);       % solver status (0 = success)

x_history(:, 1) = cfg.x0;           % store initial state at column 1

for i = 1:N_sim

    % 1. Update initial state constraint x0 = x_curr
    x_now = x_history(:, i);
    ocp_solver.set('constr_x0', x_now);

    % 2. Solve OCP and record MATLAB wall-clock time
    t0 = tic;
    ocp_solver.solve();
    t_wall(i) = toc(t0);

    % 3. Read first optimal input u0, solver status, and internal timers
    u0            = ocp_solver.get('u', 0);
    status_log(i) = ocp_solver.get('status');
    t_sol(i)      = ocp_solver.get('time_tot');
    t_lin(i)      = ocp_solver.get('time_lin');
    t_sim(i)      = ocp_solver.get('time_sim');
    t_QP(i)       = ocp_solver.get('time_qp_sol');

    % 4. Step physical world forward by one control step (0.02 s)
    x_history(:, i + 1) = sim_solver.simulate(x_now, u0);
    u_history(:, i)     = u0;

end

%% Block 4: Exclude cold start and print timing statistics [ms]
warmup = 5;
idx    = (warmup + 1):N_sim;        % evaluate steps 6..150

fprintf('\n=== Closed-Loop Timing (steps %d..%d, unit: ms) ===\n', warmup + 1, N_sim);
fprintf('Success rate (status==0): %.1f%% (%d/%d)\n', ...
    100 * mean(status_log(idx) == 0), sum(status_log(idx) == 0), numel(idx));
fprintf('Final state x_end       : [%.4f, %.4f, %.4f, %.4f]\n\n', x_history(:, end));

metrics = { ...
    'time_tot (internal)',   t_sol;  ...
    'time_lin (linearize)',  t_lin;  ...
    'time_sim (integrator)', t_sim;  ...
    'time_qp  (HPIPM QP)',   t_QP;   ...
    'tic/toc  (MATLAB wall)', t_wall};

fprintf('%-24s | %8s | %8s | %8s\n', 'Metric', 'Mean', 'P95', 'Max');
fprintf('%s\n', repmat('-', 1, 56));
for k = 1:size(metrics, 1)
    vals_ms = metrics{k, 2}(idx) * 1e3;         % convert seconds to ms
    s       = sort(vals_ms);
    p95     = s(ceil(0.95 * numel(s)));         % 95th percentile (base MATLAB)
    fprintf('%-24s | %8.3f | %8.3f | %8.3f\n', ...
        metrics{k, 1}, mean(vals_ms), p95, max(vals_ms));
end

%% Block 5: Plot state trajectories and control input
ts = (0:N_sim) * cfg.dt;            % time axis: [0, 0.02, ..., 3.0] s

figure('Name', 'Pendulum NMPC States');
labels = {'x [m]', 'dx [m/s]', 'alpha [rad]', 'dalpha [rad/s]'};
for k = 1:4
    subplot(4, 1, k);
    plot(ts, x_history(k, :), 'LineWidth', 1.5);
    ylabel(labels{k});
    grid on;
end
xlabel('t [s]');

figure('Name', 'Pendulum NMPC Input');
stairs(ts(1:end-1), u_history, 'LineWidth', 1.5);
ylabel('F [N]');
xlabel('t [s]');
grid on;