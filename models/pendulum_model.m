function model = pendulum_model()
    import casadi.*
    
    % Physical constant
    M = 1.0;    % mass of block
    m = 0.1;    % mass of boll
    l = 0.8;    % length of pole
    g = 9.81;   % gravity

    % Declare CasADi variable
    x      = SX.sym('x');
    dx     = SX.sym('dx');
    alpha  = SX.sym('alpha');
    dalpha = SX.sym('dalpha');
    F      = SX.sym('F');
    X      = vertcat(x, dx, alpha, dalpha); % vertical vector

    % Kinetic model
    denom = M + m*sin(alpha)^2;
    ddx = (F + m*l*dalpha^2*sin(alpha) - m*g*sin(alpha)*cos(alpha)) / denom;
    ddalpha = ((M + m)*g*sin(alpha) - cos(alpha)*(F + m*l*dalpha*sin(alpha))) / (l*denom);
    Xdot = vertcat(dx, ddx, dalpha, ddalpha);

    % Package and return
    model = AcadosModel();
    model.name        = 'pendulum_cart';
    model.x           = X;
    model.u           = F;
    model.f_expl_expr = Xdot;

end