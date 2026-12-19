function [u_true, predictions, residuals] = inversion_2d(A_mat,Model_damp,...
    elev_padded,lower_bound,upper_bound,u_mean,nn_grid,m_max,DEM,S,A)

% Setting lower and upper bounds on solution, prior uplift
Nvars = nn_grid * m_max;
u_pr=zeros(Nvars,1);
u_pr(:)=u_mean;
lb = -u_pr - lower_bound;
ub=zeros(Nvars,1);
ub(:) = upper_bound;
ub = ub - u_pr;

% Getting node elevations with zero base level

node_ix = S.ix;
[z0, ~] = zerobaselevel(S, DEM);
node_z = z0(node_ix);
node_z = double(node_z);

% Solving system

opts = optimoptions('lsqlin', ...
    'Algorithm','interior-point', ...
    'Display','iter', ...
    'MaxIterations', 50, ...
    'OptimalityTolerance', 1e-12, ...
    'StepTolerance', 1e-12);

u = lsqlin(Model_damp, elev_padded, [],[],[],[], ...
    lb, ub, u_pr, opts);

u_true = u + u_pr;
predictions = A_mat*u_true;
residuals = node_z - predictions;
