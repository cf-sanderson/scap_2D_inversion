function [A, Model_damp, elev_padded] = build_matrices(tau,DEM,...
    S,deltat,t_total,alpha_s,alpha_t,u_mean,...
    grid_size,error_val,xbounds,ybounds)

m_max = floor((t_total)/deltat)+1; % Number of timesteps

% Setting up indices

node_id = (1:numel(S.ix))'; % Maps to node_ix
n = numel(node_id); % Number of nodes
[~, receiver_id] = ismember(S.ixc, S.ix); % Complements node_id
node_ix = S.ix;

% Retrieving tau at each node

node_tau = tau(node_ix); % (yr)

% Calculating x, y and z values; setting base z value to 0

node_x = S.x(node_ix);
node_y = S.y(node_ix);

[z0, ~] = zerobaselevel(S, DEM);
node_z = z0(node_ix);
node_z = double(node_z);

% Preparing for row_fill

% Determining which points lie above the peneplain

pene = ones(n,1); % All points currently above peneplain
n_pene=0;
n_strath=0;

outlet = zeros(length(tau),1);
outlet(tau==0) = 1;

% Setting vertical error

error = zeros(n,1);
error(:) = error_val;

% Creating coarse grid

nx_grid = 1 + ceil((xbounds(2) - xbounds(1)) / grid_size); % i.e. x_diff / grid_size
ny_grid = 1 + ceil((ybounds(2) - ybounds(1)) / grid_size); % i.e. y_diff / grid_size
nn_grid = nx_grid * ny_grid; % Total number of grid squares

Nvars = nn_grid * m_max;    % number of unknown uplift parameters
Ndata  = n;                 % number of elevation equations
Ntotal = Ndata + 2 * Nvars; % full stacked row count for Model_damp

% Create index mapping node to coarse grid cell
node_i = floor( (node_x - xbounds(1)) / grid_size ) + 1;
node_j = floor( (node_y - ybounds(1)) / grid_size ) + 1;

% Clamp to valid indices (safety)
node_i = max(1, min(nx_grid, node_i));
node_j = max(1, min(ny_grid, node_j));

node_gridlocation = node_i + (node_j - 1) * nx_grid;  % 1..nn_grid

% Building matrices

% First pass to count non-zeros in A

count_nz = 0;
f = waitbar(0, 'Starting');
for irow = 1:n
    waitbar(irow/n, f, sprintf('Calculating size of matrix A: %d %%', floor(irow/n*100)));
    filled_row = row_fill(irow, m_max, receiver_id, node_tau, deltat, n, node_gridlocation, Nvars);
    count_nz = count_nz + nnz(filled_row);
end
close(f);

Ai = zeros(count_nz,1); Aj = zeros(count_nz,1); Av = zeros(count_nz,1);

% Second pass to fill triplets and build A

p = 0;
f = waitbar(0, 'Starting');
for irow = 1:n
    waitbar(irow/n, f, sprintf('Building matrix A: %d %%', floor(irow/n*100)));
    filled_row = row_fill(irow, m_max, receiver_id, node_tau, deltat, n, node_gridlocation, Nvars);
    nz = find(filled_row);
    for k = nz.'
        p = p + 1;
        Ai(p) = irow;        % data row
        Aj(p) = k;           % full_index (grid×time) directly
        Av(p) = filled_row(k);
    end
end
close(f);

% Assembling A

A = sparse(Ai(1:p), Aj(1:p), Av(1:p), n, Nvars);

% Building spatial weighting matrix W

% Calculating number of non-zeros

nnzW = 0;
for sp = 1:nn_grid
    % compute (i,j) for sp if needed (neighbors)
    % neighbors exist if not on domain edges
    for t = 1:m_max
        entries = 1; % center
        % left
        [ci, cj] = ind2sub([nx_grid, ny_grid], sp);
        if ci > 1, entries = entries + 1; end
        if ci < nx_grid, entries = entries + 1; end
        if cj > 1, entries = entries + 1; end
        if cj < ny_grid, entries = entries + 1; end
        nnzW = nnzW + entries;
    end
end

% Building W

Wi = zeros(nnzW,1); Wj = zeros(nnzW,1); Wv = zeros(nnzW,1);
p = 0;
for sp = 1:nn_grid
    % convert sp -> (ci, cj)
    cj = floor((sp-1)/nx_grid) + 1;
    ci = sp - (cj-1)*nx_grid;
    % neighbor spatial indices
    left_sp  = sp - 1;         right_sp = sp + 1;
    up_sp    = sp + nx_grid;  down_sp  = sp - nx_grid;
    for t = 1:m_max
        row_idx = t + (sp-1)*m_max;
        % center diagonal weight = number of neighbors
        diag_w = 0;
        % left neighbour
        if ci > 1
            col_idx = t + (left_sp-1)*m_max;
            p = p + 1; Wi(p)=row_idx; Wj(p)=col_idx; Wv(p)=-1;
            diag_w = diag_w + 1;
        end
        % right neighbour
        if ci < nx_grid
            col_idx = t + (right_sp-1)*m_max;
            p = p + 1; Wi(p)=row_idx; Wj(p)=col_idx; Wv(p)=-1;
            diag_w = diag_w + 1;
        end
        % down neighbour
        if cj > 1
            col_idx = t + (down_sp-1)*m_max;
            p = p + 1; Wi(p)=row_idx; Wj(p)=col_idx; Wv(p)=-1;
            diag_w = diag_w + 1;
        end
        % up neighbour
        if cj < ny_grid
            col_idx = t + (up_sp-1)*m_max;
            p = p + 1; Wi(p)=row_idx; Wj(p)=col_idx; Wv(p)=-1;
            diag_w = diag_w + 1;
        end
        % centre
        p = p + 1; Wi(p)=row_idx; Wj(p)=row_idx; Wv(p)=diag_w;
    end
end

W = sparse(Wi(1:p), Wj(1:p), Wv(1:p), Nvars, Nvars);

% Applying spatial damping alpha

W = alpha_s * W;
fprintf('W built: size %d x %d, nnz=%d\n', size(W,1), size(W,2), nnz(W));

% Building time-weighting matrix Wt

% per spatial cell, per time: up to 3 entries (t-1, t, t+1)

nnzWt = nn_grid * ( (m_max-1)*2 + 1 ); % rough exact
Wt_i = zeros(nnzWt,1); Wt_j = zeros(nnzWt,1); Wt_v = zeros(nnzWt,1);
p = 0;
for sp = 1:nn_grid
    for t = 1:m_max
        row_idx = t + (sp-1)*m_max;
        % t-1
        if t > 1
            p = p + 1; Wt_i(p)=row_idx; Wt_j(p)=row_idx-1; Wt_v(p)=-1;
        end
        % t+1
        if t < m_max
            p = p + 1; Wt_i(p)=row_idx; Wt_j(p)=row_idx+1; Wt_v(p)=-1;
        end
        % centre
        diag_w = 2;
        if t == 1, diag_w = diag_w - 1; end
        if t == m_max, diag_w = diag_w - 1; end
        p = p + 1; Wt_i(p)=row_idx; Wt_j(p)=row_idx; Wt_v(p)=diag_w;
    end
end

Wt = sparse(Wt_i(1:p), Wt_j(1:p), Wt_v(1:p), Nvars, Nvars);

% Applying temporal damping alpha_t

Wt = alpha_t * Wt;
fprintf('Wt built: size %d x %d, nnz=%d\n', size(Wt,1), size(Wt,2), nnz(Wt));

% Building data weighting matrix Wd of size (Ndata + 2*Nvars)

Wd_diag = zeros(Ntotal,1);
% data weights (first Ndata)
Wd_diag(1:Ndata) = 1 ./ error(:);    % ensure error has no zeros
% regularisation blocks: keep identity in Wd (W and Wt are already scaled by alpha_s/alpha_t)
Wd_diag(Ndata + (1:Nvars)) = 1.0;
Wd_diag(Ndata + Nvars + (1:Nvars)) = 1.0;

Wd = spdiags(Wd_diag, 0, Ntotal, Ntotal);

fprintf('Wd built: size %d x %d\n', size(Wd,1), size(Wd,2));


% Combining matrices as Model_damp

Model_damp = [
    A;
    W;
    Wt
];

% Apply per-row weights
Model_damp = Wd * Model_damp;

% Building data vector

elev_padded = zeros(Ntotal,1);

u_pr=zeros(Nvars,1);
u_pr(:)=u_mean;

% top block: real elevation data residuals
elev_padded(1:Ndata) = node_z - A*u_pr;

% smoothing blocks: RHS = 0
% (already zero)

elev_padded = Wd * elev_padded;