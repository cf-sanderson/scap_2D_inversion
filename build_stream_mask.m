function [stream_mask] = build_stream_mask(S, grid_size, xbounds, ybounds)

nx_grid = 1 + ceil((xbounds(2) - xbounds(1)) / grid_size); % i.e. x_diff / grid_size
ny_grid = 1 + ceil((ybounds(2) - ybounds(1)) / grid_size); % i.e. y_diff / grid_size

xv = xbounds(1) + (0:nx_grid-1)*grid_size;   % x-edges of each square
yv = ybounds(1) + (0:ny_grid-1)*grid_size;   % y-edges of each square
[xg, yg] = meshgrid(xv, yv);

stream_mask = zeros(ny_grid,nx_grid);

for j = 1:ny_grid-1
    for i = 1:nx_grid-1

        xvert = [xg(j,i),   xg(j+1,i),   xg(j+1,i+1), xg(j,i+1), xg(j,i)];
        yvert = [yg(j,i),   yg(j+1,i),   yg(j+1,i+1), yg(j,i+1), yg(j,i)];

        inside = inpolygon(S.x, S.y, xvert, yvert);

        if any(inside)
            stream_mask(j,i) = 1;
        end
    end
end

% Filling 'lake' (4-way) 0 grid squares

for j = 2:ny_grid-1
    for i = 2:nx_grid-1
        if stream_mask(j,i) == 0
            up = stream_mask(j-1,i);
            down = stream_mask(j+1,i);
            left = stream_mask(j,i-1);
            right = stream_mask(j,i+1);
            ones = up & down & left & right;
            if ones
                stream_mask(j,i) = 1;
            end
        end
    end

end