% ================= USER PARAMETERS =================
sampling      = 5;     % fine sampling
roughsampling = 20;    % rough sampling (preview only)
load = false; % Should data be loaded?
plotroi = false;
plotsurface = true;
plothole = true;
plotnohole = true;
plotholemap = true;
plotoutlines = true;
plotcircles = false; %false
depthmapFromPlane = true; %false
nanFill = false; %false
depthmapHoleOverlay = true;
holedepthlines = false; %false
holeidoverlay = true;
plotinpaint = true;   % visualise regionfill result
plotresults = true;

samplemode = false; % allows single hole to be outlined when 'holeidoverlay' is true. 
% leave samplehole empty if not using.
samplehole = ;

medianfilter = false;
sizeandborderfilter = true;
% Weight threshold defined
w_thresh = 0.99; % This is adjusted until surface is properly selected. 
median_window = round(35 / sampling);

targetsize = 75; % Expected hole size in microns. 
k_low  = 0.75; %2    % low threshold for hole size (targetsize * 1-k_low)
k_high = 1.5; %3    % high threshold for hole size (targetsize * 1+k_high)
k_depth = 8; %4     % Depth std deviation cutoff. Higher = less strict
% ================= LOAD DATA =================
if load == true
    [data] = AliconaReader(); % alicona data is loaded into [data] by 
    % aliconareader().
    % Throws errors if .bmp files are in the same location as the .AL3D.
    
    % these are chars and need to be doubles. 
    pixelX = str2double(data.Header.PixelSizeXMeter); 
    pixelY = str2double(data.Header.PixelSizeYMeter);
    
    % ================= ROUGH PREVIEW (FAST) =================
    % x and y id rough are populated with indexes at interval 'roughsample'.
    % This sample speeds up loading of preview image.  
    x_idx_rough = 1:roughsampling:size(data.DepthData, 2);
    y_idx_rough = 1:roughsampling:size(data.DepthData, 1);
    
    % meshgrid used to populates each row of X_rough to x_idx_rough and same
    % for Y with columns. The resulting matricies therfore have the same size.  
    [X_rough, Y_rough] = meshgrid(x_idx_rough, y_idx_rough); 
    
    % These pixel indexes are then converted to coordinate indexes by
    % multiplying by the pixel to distance ratios pixelX and pixelY. 
    X_rough = pixelX * X_rough;
    Y_rough = pixelY * Y_rough;
    
    % Z_rough is populated using the x and y pixel indexes. The values returned
    % from depth data is the depth in units of distance (not pixel). 
    Z_rough = double(data.DepthData(y_idx_rough, x_idx_rough));
    
    % We set values of depth that are really large to NaN as these are invalid
    % points. NaN must be used as the data is in matrix form. Essentially just
    % a placeholder for a datapoint to removed when in vector form. 
    Z_rough(Z_rough > 10000) = NaN;
    
    % The roughly sampled data is plotted using scatter. arguments are x, y,
    % markersize, color. So here Z_rough(:) is being plotted as color. Axis
    % image sets the x and y axis scales to be equal so the data is not
    % distorted. 
    figure;
    scatter(X_rough(:), Y_rough(:), 3, Z_rough(:), 'filled');
    axis image;
    xlabel('x (m)');
    ylabel('y (m)');
    title('Select two diagonal corners of ROI');
    colorbar;
    colormap(jet);
    
    % ================= USER ROI SELECTION =================
    % User selected coords are taken and stored.
    [x_sel, y_sel] = ginput(2);
    
    % These inputs are then converted to min and max points enclosing the ROI.
    xmin = min(x_sel);
    xmax = max(x_sel);
    ymin = min(y_sel);
    ymax = max(y_sel);
    
    % ================= FINE DATA GRID =================
    % As above, x idx and y idx are initilised with pixel indexes at fine
    % sampling rate up to size of depthdata. 
    x_idx = 1:sampling:size(data.DepthData, 2);
    y_idx = 1:sampling:size(data.DepthData, 1);
    
    % X and Y matricies are created using x_idx and y_idx
    [X, Y] = meshgrid(x_idx, y_idx);
    
    % These are then scaled to real coordinte sizes. 
    X = pixelX * X;
    Y = pixelY * Y;
    
    % And as before, the Z data is taken at points y_idx and x_idx and values
    % greater than 10000 are removed. 
    Z = double(data.DepthData(y_idx, x_idx));
    Z(Z > 10000) = NaN;
    
    % ================= APPLY ROI IN PHYSICAL SPACE =================
    % The user inputs we collected above are in physical coordinates, not pixel
    % indicies, so we crop the X and Y physical coords and save this as a mask.
    roi_mask = (X >= xmin) & (X <= xmax) & ...
               (Y >= ymin) & (Y <= ymax);
    
    % get row and column indices that contain at least 1 ROI point (basically
    % just ones that are not zero). We do it like this as we have the data in
    % matrix form (for processing later). 
    roi_rows = find(any(roi_mask, 2));
    roi_cols = find(any(roi_mask, 1));
    
    row_min = roi_rows(1);
    row_max = roi_rows(end);
    
    col_min = roi_cols(1);
    col_max = roi_cols(end);
    
    % Crop the data (X, Y, Z) to the user selected range
    X_roi = X(row_min:row_max, col_min:col_max);
    Y_roi = Y(row_min:row_max, col_min:col_max);
    Z_roi = Z(row_min:row_max, col_min:col_max);
end
% ================= VISUALISE FINE ROI =================
if plotroi == true
    % FOR DEBUG - shows the selected region of interest.
    figure;
    surf(X_roi, Y_roi, Z_roi, 'EdgeColor', 'interp');
    axis image;
    xlabel('x (m)');
    ylabel('y (m)');
    zlabel('z (m)');
    title('Fine-sampled surface within selected ROI');
    view([-53, 40]);
    colormap(jet);
    colorbar;
end
% ================= PREPARE DATA FOR PLANE FITTING =================
% Plane fitting is done in vector form. We use preparesurfacedata to
% convert matrix form to vector form and remove any NaNs. 
[Xplot,Yplot,Zplot] = prepareSurfaceData(X_roi,Y_roi,Z_roi);

% ================= FIT PLANE TO SURFACE =================
% We now use an iterative sequence to fit a plane to the data. 
% Below is the 'first guess', then weights are assigned to each point, with
% decreased weight for points far away from the surface so that the holes
% are progressively removed from the data affecting the surface fitting. 

[sf,fitinfo(1)] = fit([Xplot,Yplot],Zplot,'poly33');

% Iterative weighting
nIter = 5;                % Number of iterations
sigma = std(Zplot);            % scale parameter
epsilon = 1e-12;           % avoid divide-by-zero

for k = 1:nIter

    % Evaluate plane
    z_fit = sf(Xplot, Yplot);

    % Residuals (distance from plane)
    r = Zplot - z_fit;

    % Robust weights (Tukey / Gaussian style)
    w = exp(-(r.^2) / (2*sigma^2));

    % Weight points above the plane at maximum weight (1). These points are most
    % likely surface points. 
    w(r > 0) = 1;
    
    % Refit with updated weights
    [sf, fitinfo(k+1)] = fit([Xplot,Yplot], Zplot, 'poly33', 'Weights', w);
    coeffs = coeffvalues(sf);
    
end

% ================= MAP WEIGHTS BACK TO GRID =================
% In order to use the weights with matrix data we need to convert the
% vector weights back to a grid. First we create the weight matrix, W, as
% the size of the depth data.
W = NaN(size(Z_roi));              % full grid

% The depth data has NaN points in it, but we removed them from the data
% used to calculate the weights with preparesurfacedata, so these matricies
% are different sizes. We create a mask for points that are not NaN
% so we can use w. 
valid_mask = ~isnan(Z_roi);        % points used in fitting

% By evaluating W at all points of valid mask, W(valid_mask) is addressed 
% in vector form which allows us to set equal to the vector, w. 
W(valid_mask) = w;                 % insert weights at valid points

% ================= USE WEIGHTS TO DEIFNE HOLEY DATA =================
% We can now use the weights to define what is hole data (below surface)
% and what is surface data using a threshold value. 

% Hole mask generated based on weight threshold
hole_mask = W < w_thresh;
surface_mask = W > w_thresh;

% DEBUG: Depth data with only holes and only surface is caluclated to check that
% holes / surface are properly selected. Only calculated if needed.
if plotnohole == true
    Z_noholes = Z_roi;          % copy of surface
    Z_noholes(hole_mask) = NaN;  % set hole pixels to NaN
end
if plothole == true
    Z_holes = Z_roi; % same as above
    Z_holes(surface_mask) = NaN; 
end
% ================= SEPERATE THE HOLES =================
% As per reference paper, a median window is used to smooth the data as the
% granular structure of electrode material leads to detection errors. 
if medianfilter == true 
    hole_mask = medfilt2(hole_mask, ...
                         [median_window median_window], ...
                         'symmetric');
end 

% Group the holes using bwconncomp of the 2D depth image. Hence, conn of 8 
% is used. 
CC = bwconncomp(hole_mask, 8);

% Create hole map
hole_id_map = zeros(size(hole_mask));
for i = 1:CC.NumObjects
    hole_id_map(CC.PixelIdxList{i}) = i;
end

% ================= CLEAN HOLE DATA =================
% Create a mask of the outside edges of the sample
if sizeandborderfilter == true
    border_mask = false(size(hole_mask));
    border_mask(1,:)   = true;
    border_mask(end,:) = true;
    border_mask(:,1)   = true;
    border_mask(:,end) = true;
    
    valid_holes = true(CC.NumObjects,1);
    
    % Holes touching border of the hole mask are removed as these may be
    % partial holes and will affect diameter / vol calcs. They are 
    % identified here.  
    for i = 1:CC.NumObjects
        if any(border_mask(CC.PixelIdxList{i}))
            valid_holes(i) = false;
        end
    end

  % Pixel area allows conversion of meters to pixels
  pixel_area = (sampling * pixelX) * (sampling * pixelY);
  
  % Meanpixels is targetsize (of hole) in pixels. Replaced actual mean of 
  % pixel size data as this was unreliable.
  mean_pixels = (pi() * ((targetsize * 1e-6)^2)/4)/pixel_area;
 
  % Pixel counts calculated
  pixel_counts = zeros(CC.NumObjects,1);
    for i = 1:CC.NumObjects
        pixel_counts(i) = numel(CC.PixelIdxList{i});
    end
  
    % Threshold definition (LOWER and UPPER)  
    pixel_threshold_low  = mean_pixels * (1 - k_low);
    pixel_threshold_high = mean_pixels * (1 + k_high);
    
    % Remove holes that touch border OR are too small OR too big
    for i = 1:CC.NumObjects
        if ~valid_holes(i) || ...
           (pixel_counts(i) < pixel_threshold_low) || ...
           (pixel_counts(i) > pixel_threshold_high)
    
            hole_id_map(CC.PixelIdxList{i}) = 0;   % remove offending hole
        end
    end

    % RENUMBER HOLE IDs AFTER REMOVING INVALID HOLES
    % Get old hole IDs
    old_ids = unique(hole_id_map);
    old_ids(old_ids == 0) = [];    % remove background ID
    
    new_map = zeros(size(hole_id_map));
    counter = 1;
    
    for k = 1:numel(old_ids)
        id = old_ids(k);
        new_map(hole_id_map == id) = counter;
        counter = counter + 1;
    end
    
    hole_id_map = new_map;
end

% ================= CALCULATE HOLE GEOMETRIC CENTER AND RADIUS =================

% Find unique hole IDs
unique_holes = unique(hole_id_map);
unique_holes(unique_holes == 0) = [];   % remove background

num_holes = numel(unique_holes);

% Initilise arrays
geom_centres   = zeros(num_holes, 2);   % [xc, yc]
geom_radii     = zeros(num_holes, 1);
geom_diameters = zeros(num_holes, 1);
geom_std_r     = zeros(num_holes, 1);
radiusmax     = zeros(num_holes, 1);
radiusmin     = zeros(num_holes, 1);

bin_holes = hole_id_map > 0;

% Hole boundary ring stored
eroded    = imerode(bin_holes, ones(3));      % shrink by 1 pixel
boundary_mask_all = bin_holes & ~eroded;      % boundary = outer shell


% Loop through holes
for k = 1:num_holes

    hole_id = unique_holes(k);

    % Estimate geometric center
    mask_all = (hole_id_map == hole_id);
    x_all = X_roi(mask_all);
    y_all = Y_roi(mask_all);

    xc = mean(x_all);
    yc = mean(y_all);

    geom_centres(k,:) = [xc, yc];

    % Isolate boundary pixels (for circle fitting)
    mask_boundary = (hole_id_map == hole_id) & boundary_mask_all;

    x_edge = X_roi(mask_boundary);
    y_edge = Y_roi(mask_boundary);

    % Compute radius from boundary pixels
    radius = sqrt((x_edge - xc).^2 + (y_edge - yc).^2);
    radiusmax(k) = max(radius);
    radiusmin(k) = min(radius); 
    R = mean(radius);
    geom_radii(k) = R;
    geom_diameters(k) = 2 * R;

    % Roundness / circularity metric
    geom_std_r(k) = std(radius);

end

% ========== Interpolate NaNs using surrounding data ==========

Z_work = Z_roi;

nan_mask = isnan(Z_work);
valid_mask = ~nan_mask;

% Coordinates of valid data
xs = X_roi(valid_mask);
ys = Y_roi(valid_mask);
zs = Z_work(valid_mask);

% Build interpolant from surrounding surface
F = scatteredInterpolant(xs, ys, zs, 'natural', 'nearest');

% Fill NaNs
Z_work(nan_mask) = F(X_roi(nan_mask), Y_roi(nan_mask));

Z_roi = Z_work;

% Depth map
depth_map = sf(X_roi, Y_roi) - Z_roi;
depth_map(depth_map < 0) = 0;


% ========== Volume and depth calculation ==========
hole_volumes_m3 = zeros(num_holes, 1);
hole_depths_98p_m = zeros(num_holes, 1);
hole_depths_max = zeros(num_holes, 1);

for k = 1:num_holes
    hid = unique_holes(k);

    % Pixel mask for this hole
    mask = (hole_id_map == hid);

    % Extract depths for this hole from depth map calculated earlier.
    d = depth_map(mask);

    % 98th percentile depth
    hole_depths_98p_m(k) = prctile(d, 98);
    hole_depths_max(k) = prctile(d,100);
    % Volume = sum of (depth * pixel area)
    hole_volumes_m3(k) = sum(d) * pixel_area; % equivilant to sum(d*pixel_area)
end


% ========== REMOVE HOLES THAT ARE TOO SHALLOW ==========

depths = hole_depths_98p_m;    % robust depths in meters

% Compute stats
mean_depth = mean(depths, 'omitnan');
std_depth  = std(depths,  'omitnan');

% Threshold definition
depth_threshold_low = mean_depth - k_depth * std_depth;
%depth_threshold_low = max(depth_threshold_low, 0.3 * mean_depth); 

% Logical mask of which holes to keep
keep_hole = true(num_holes,1);
for k = 1:num_holes
    if depths(k) < depth_threshold_low
        keep_hole(k) = false;
    end
end

% Remove shallow holes
for k = 1:num_holes
    if ~keep_hole(k)
        hole_id_map(hole_id_map == unique_holes(k)) = 0;
    end
end

% Renumber holes for accurate hole count
old_ids = unique(hole_id_map);
old_ids(old_ids==0) = [];

new_map = zeros(size(hole_id_map));
counter = 1;
for i = 1:numel(old_ids)
    new_map(hole_id_map == old_ids(i)) = counter;
end
hole_id_map = new_map;

% Remove entries from geometry arrays
geom_centres   = geom_centres(keep_hole, :);
geom_radii     = geom_radii(keep_hole);
geom_diameters = geom_diameters(keep_hole);
geom_std_r     = geom_std_r(keep_hole);
radiusmax = radiusmax(keep_hole);
radiusmin = radiusmin(keep_hole);

hole_depths_98p_m = hole_depths_98p_m(keep_hole);
hole_depths_max = hole_depths_max(keep_hole);
hole_volumes_m3   = hole_volumes_m3(keep_hole);

% Update hole list and count
num_holes = sum(keep_hole);
unique_holes = 1:num_holes;

% We will convert these values for the results table
% Convert volumes from m^3 to mm^3
hole_volumes_mm3 = hole_volumes_m3 * 1e9;       % m^3 -> mm^3

% Convert depths from m to mm
hole_depths_98p_mm = hole_depths_98p_m * 1e3;   % m -> mm
hole_depths_max = hole_depths_max *1e3;

% Convert geometric diameters from m to mm
geom_diameters_mm = geom_radii * 2 * 1e3;       % m -> mm
radiusmax = radiusmax * 2 * 1e3;
radiusmin = radiusmin * 2 * 1e3;

% Store all the values in a results table
Results = table( ...
    unique_holes(:), ...
    geom_centres(:,1), geom_centres(:,2), ...        % X and Y centre positions
    geom_diameters_mm(:), ...                        % diameter in mm
    hole_depths_98p_mm(:), ...                       % depth in mm
    hole_volumes_mm3(:), ...                         % volume in mm^3
    'VariableNames', {'HoleID','Centre_x_m','Centre_y_m','Geom_Diameter_mm','Depth_98p_mm','Volume_mm3'} ...
);

% ================= DEPTH MAP (DEPTH FROM PLANE) =================
if depthmapFromPlane
    figure
    imagesc(hole_id_map > 0); axis image off; colorbar;
    title('Hole mask');

    % Show a depth map relative to plane (for shape intuition)
    mask = hole_id_map > 0;
    depth_map = NaN(size(Z_roi));
    depth_map(mask) = sf(X_roi(mask), Y_roi(mask)) - Z_roi(mask);
    imagesc(depth_map); axis image off; colorbar;
    title('Depth map (fitted plane reference)');
end

% ================= 2D DEPTH MAP WITH HOLE DIAMETERS OVERLAYED =================
if depthmapHoleOverlay
    figure; hold on;
    
    % Plot depth map in 2D
    imagesc(X_roi(1,:), Y_roi(:,1), depth_map);
    set(gca,'YDir','normal');        % Cartesian Y orientation
    colormap(jet); 
    colorbar;
    axis image;
    title('2D Depth Map with Hole Diameters Overlayed');
    xlabel('x (m)');
    ylabel('y (m)');
    
    % Overlay circles from geometric centres + radii
    theta = linspace(0, 2*pi, 200);
    
    for k = 1:num_holes
    
        % Hole centre coordinates
        xc = geom_centres(k,1);
        yc = geom_centres(k,2);
    
        % Radius
        R  = geom_radii(k);
    
        % Circle parametric coords
        cx = xc + R*cos(theta);
        cy = yc + R*sin(theta);
    
        % Draw circle
        plot(cx, cy, 'w-', 'LineWidth', 1.5);
    
        % Mark centre
        plot(xc, yc, 'wx', 'MarkerSize', 8, 'LineWidth', 1.5);
    end
    
    hold off;
end

% ================= PLOT THE NOHOLE DATA =================
if plotnohole == true   
figure; hold on;
surf(X_roi, Y_roi, Z_noholes,'EdgeColor', 'interp');
 daspect([1 1 1]); 
 view([-53 40]);
 axis tight;
 hold off
end
% ================= PLOT THE HOLE DATA AND / OR SURFACE =================
if plotsurface == true
 figure
  hold on;
  set(gca,'XColor', 'none','YColor','none')
  set(gca, 'color', 'none');
% =======================
    % 1) Build plane grid once
    % =======================
    nx = 80; ny = 80;
    xg = linspace(min(Xplot), max(Xplot), nx);
    yg = linspace(min(Yplot), max(Yplot), ny);
    [Xg, Yg] = meshgrid(xg, yg);
    Zg = sf(Xg, Yg);

    % =======================
    % 2) Create the FIRST axes: the plane (fixed colour)
    % =======================
    ax1 = axes;
    surf(ax1, Xg, Yg, Zg, ...
         'EdgeColor','black', ...
         'FaceColor',[0.4 0.4 0.4], ...   % fixed grey
         'FaceAlpha',0.5);
    view(ax1, [-70 15]);
    xlabel(ax1,'x (m)');
    ylabel(ax1,'y (m)');
    zlabel(ax1,'z (m)');
    title(ax1,'Fitted Plane');

    % Use a FIXED colormap for plane
    colormap(ax1, gray);

    % =======================
    % 3) Create SECOND axes on top: scatter-coloured data
    % =======================
    ax2 = axes;
    depth_col = sf(Xplot, Yplot) - Zplot;  % depth
    scatter3(ax2, Xplot, Yplot, Zplot, 0.56, depth_col, 'filled');
    view(ax2, [-70 15]);

    % SECOND axes colormap
    colormap(ax2, jet);

    % =================================
    % 4) Sync axes positions and linking
    % =================================
    linkaxes([ax1, ax2]);

    % Overlay ax2 on ax1
    ax2.Visible = 'off';
    ax2.XColor = 'none';
    ax2.YColor = 'none';
    ax2.ZColor = 'none';
    ax2.Color = 'none';          % hide ticks/labels
    ax2.XTick = [];
    ax2.YTick = [];

    % Match size and position
    set([ax1, ax2], 'Position', [0.17 0.11 0.685 0.815]);

    % =======================
    % 5) Two independent colorbars
    % =======================
    %cb1 = colorbar(ax1,'Position',[0.05 0.11 0.03 0.815]);  % plane
    cb2 = colorbar(ax2,'Position',[0.88 0.11 0.03 0.815]);  % points
    ylabel(cb2,'Depth (m)');
hold off;
end

if plothole == true
figure; hold on
surf(X_roi, Y_roi, Z_holes,'EdgeColor', 'interp');
 daspect([1 1 1]); 
 view([-53 40]);
 hold off
end

% ================= PLOT THE HOLES OUTLINED ON ORIGINAL DATA =================
if plotoutlines == true
 figure; hold on;

% Base surface (no holes removed)
surf(X_roi, Y_roi, Z_roi, ...
     'EdgeColor','none', ...
     'FaceAlpha',0.7);

% Hole outlines
contour(X_roi, Y_roi, hole_id_map > 0, ...
        [1 1], 'k', 'LineWidth',1.2);

axis equal tight;
%view([-53 40]);
xlabel('x (m)');
ylabel('y (m)');
zlabel('z (m)');
title('Surface with detected hole outlines');

colormap(jet);
camlight; lighting gouraud;
end


% ============== Overlay of Hole Circle and Center on 3D Data =============

if plotcircles == true
figure; hold on;

% Plot original surface
surf(X_roi, Y_roi, Z_roi, ...
     'EdgeColor','none', ...
     'FaceAlpha',0.9);

% Plot the fitted plane surface (semi-transparent)

% Build a coarse grid for the fitted plane
nx = 80; ny = 80;
xg = linspace(min(X_roi(:)), max(X_roi(:)), nx);
yg = linspace(min(Y_roi(:)), max(Y_roi(:)), ny);
[Xg, Yg] = meshgrid(xg, yg);
Zg = sf(Xg, Yg);

% Draw fitted plane
surf(Xg, Yg, Zg, ...
    'EdgeColor','none', ...
    'FaceColor',[0 0 0], ...    % gray plane
    'FaceAlpha',0.25);          % transparency so holes show through

% Add holes to plot
theta = linspace(0, 2*pi, 200);

for k = 1:num_holes
    xc = geom_centres(k,1);
    yc = geom_centres(k,2);
    R  = geom_radii(k);

    % Circle coordinates in XY plane
    cx = xc + R*cos(theta);
    cy = yc + R*sin(theta);

    % Evaluate the plane at each circle point
    cz = sf(cx, cy);

    % Plot the circle on the plane surface
    plot3(cx, cy, cz, 'r-', 'LineWidth', 2);

    % Centre Z value based on plane
    zc = sf(xc, yc);

    % Plot the centre
    plot3(xc, yc, zc, 'rx', 'MarkerSize', 1, 'LineWidth', 2);
end

xlabel('x (m)');
ylabel('y (m)');
zlabel('z (m)');
title('Hole Centres and Diameters Aligned to Fitted Plane');
view([-53 40]);

hold off;
end

% ================= PLOT 3D with Depth Lines =================
if holedepthlines
    figure; hold on;
    
    % 3D surface
    surf(X_roi, Y_roi, Z_roi, 'EdgeColor','none','FaceAlpha',0.55);
    colormap(jet);
    axis equal tight;
    view([-53 40]);
    xlabel('x (m)'); ylabel('y (m)'); zlabel('z (m)');
    title('Hole Depth Lines');
    
    for i = 1:num_holes
        
        % Mask for this hole
        mask = (hole_id_map == i);
        
        x = X_roi(mask);
        y = Y_roi(mask);
        z_meas = Z_roi(mask);
        z_plane = sf(x, y);
    
        % Depths again
        depths = z_plane - z_meas;
    
        % ---- Find pixel whose depth is closest to the stored value ----
        target_depth = hole_depths(i);
        [~, idx] = min(abs(depths - target_depth));
    
        % Coordinates of robust deepest point
        xdeep = x(idx);
        ydeep = y(idx);
        ztop  = z_plane(idx);
        zbot  = z_meas(idx);
    
        % Draw depth line
        plot3([xdeep xdeep], [ydeep ydeep], [ztop zbot], ...
              'y-', 'LineWidth', 1.5);
    
        % Bottom point (optional)
        plot3(xdeep, ydeep, zbot, 'yo', 'MarkerSize', 2, 'MarkerFaceColor','y');
    
    end
    
    hold off;
end

if holeidoverlay
% ================= 2D With Hole ID Overlayed =================
    
    figure; hold on;
    
    % Plot depth map
    imagesc(X_roi(1,:), Y_roi(:,1), depth_map);
    set(gca,'YDir','normal');  
    colormap(jet);
    colorbar;
    axis image;
    title('2D Depth Map with Hole IDs Overlayed');
    xlabel('x (m)'); 
    ylabel('y (m)');
    
    % Iterate through each final hole
    theta = linspace(0, 2*pi, 200);
    
    for k = 1:num_holes
    
        % Extract geometry
        xc = geom_centres(k,1);
        yc = geom_centres(k,2);
        R  = geom_radii(k);
    
        % Draw hole outline as a circle
        cx = xc + R*cos(theta);
        cy = yc + R*sin(theta);
        plot(cx, cy, 'w-', 'LineWidth', 0.5);
    
        
        % --- Hole ID label (this is the important part) ---
      if samplemode == true
      if k == samplehole
        text(xc, yc, sprintf('%d', k), ...
             'Color','w', 'FontSize',10, 'FontWeight','bold', ...
             'HorizontalAlignment','center', 'VerticalAlignment','middle');
      end
      else
          text(xc, yc, sprintf('%d', k), ...
             'Color','w', 'FontSize',10, 'FontWeight','bold', ...
             'HorizontalAlignment','center', 'VerticalAlignment','middle');
      end
      end
    
    hold off;
end