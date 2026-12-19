function filled_row = row_fill(irow,m_max,receiver_id,node_tau,deltat,n,node_gridlocation,Nvars)
% row_fill_edit: safe row_fill that writes columns in grid×time ordering
% Inputs:
%  - irow,i,m_max,row_id,receiver,tau,deltat,n : as before
%  - node_spatial : 1..nn_grid mapping for each river node
%  - nn_grid : number of spatial cells (optional but useful)
%
% Output:
%  - filled_row : length Nvars (nn_grid*m_max), with positive entries for
%                  the column indices in grid×time ordering.

filled_row = zeros(Nvars,1);

% start at node irow (node index)
q = irow;
GlobalTime = node_tau(q);       % (yr)
itime = 1;                 % Starting at youngest timestep
LocalTime = deltat;
%nn_grid_active = Nvars / m_max;

if GlobalTime <= 0
    return
end

while GlobalTime > 0

    % Finding which coarse grid square q sits on
    sp_index = node_gridlocation(q);

    % Finding the column related to grid square at correct timestep
    %icolumn = (sp_index-1)*m_max + (m_max + 1 - itime); % Time major
    %(timesteps reversed)
    icolumn = (sp_index-1)*m_max + itime; % Time major
    %icolumn = (itime-1)*nn_grid_active + sp_index; % Grid major

    % Defensive check to be sure column is within bounds
    if icolumn < 1 || icolumn > Nvars
        warning('row_fill_edit: icolumn out of range: %d (Nvars=%d)', icolumn, Nvars);
        break;
    end

    % Finding downstream node (0 if outlet)
    ds = receiver_id(q);

    if ds == 0
        NextTau = 0;
    else
        NextTau = node_tau(ds);
    end

    % Filling coarse grid cells
    if (GlobalTime - NextTau) >= LocalTime
        filled_row(icolumn) = filled_row(icolumn) + LocalTime;
        GlobalTime = GlobalTime - LocalTime;
        itime = itime + 1;
        LocalTime = deltat;
    else
        amount = GlobalTime - NextTau;
        if amount > 0
            filled_row(icolumn) = filled_row(icolumn) + amount;
        end
        LocalTime = LocalTime - max(0, amount);
        GlobalTime = NextTau;
        if ds == 0
            break;
        end
        q = ds;
    end

    if itime > m_max
        break;
    end
end

end
