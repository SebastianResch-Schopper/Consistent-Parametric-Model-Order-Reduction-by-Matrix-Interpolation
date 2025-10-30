function [K, D, M, F, G, S, S_unit_classes, classificationModel] = ...
    AdaptiveSamplingClustering(Kred, Dred, Mred, Fred, Gred, V, S, ...
    Bounds, modelFun, MORmethod, options)

%--% Input:
% Kred: cell containing the sampled reduced stiffness matrices
% Dred: cell containing the sampled reduced damping matrices
% Mred: cell containing the sampled reduced mass matrices
% Fred: cell containing the sampled reduced input vectors/matrices
% Gred: cell containing the sampled reduced output vectors/matrices
% V: cell containing the sampled reduced bases
% S: sample points, one sample per row
% Bounds: bounds of the real parameter space, the first row contains the
% lower bounds of all parameters, the second row the upper bounds
% modelFun: function handle to model
% MORmethod: string, whether modal truncation with dominance (MT_dominance) 
% or first r smallest modes (MT_smallestAbs) shall be used
% options: structure containing the hyperparameters
%   - theta_lT: lower threshold for subspace angles, defines consistency
%   - theta_uT: upper threshold for subspace angles, defines inconsistency
%   - d_lT: lower threshold for distance between samples
%   - d_uT: upper threshold for distance between samples
%   - d_C: maximum distance between consistent samples
%   - d_N: smallest distance to unconnected samples
%   - iterationsFindBorder: maximum number of times the algorithm to find
%                           the borders of a region should be called

%--% Output
% K, D, M, F, G: transformed reduced operators. Cell with as many entries
% as clusters have been identified. Within each cell, the transformed matrices
% stored as 3D arrays
% S: final samples, one sample per row
% S_unit_classes: Samples in unit space, stored in separate entries of the
% cell for each cluster
% classificationModel: k-nearest-neighbor model to predict which class a
% queried point belongs to

% For details of the algorithm and hyperparameters, check
% Resch-Schopper, Sebastian, Romain Rumpler, and Gerhard Müller. 
% "Inconsistency Removal of Reduced Bases in Parametric Model Order 
% Reduction by Matrix Interpolation using Adaptive Sampling and Clustering." 
% arXiv preprint arXiv:2408.10868 (2024).
%
% https://arxiv.org/abs/2408.10868


%% Get hyperparameters

% minimum amount of samples that should be in a class
minAmt = options.minAmt;

% thresholds for angle
angleConsistency = options.theta_lT;
angleInconsistency = options.theta_uT;

% maximum distance of edges between two classes (in relation to unit space)
maxDistance = options.d_uT;

% smallest distance of edges for samples with unknown consistency (in relation to unit space)
minDistance = options.d_lT;

% maximum distance of edges within a class
maxDistanceConsistency = options.d_C;

% smallest distance to unconnected samples
d_N = options.d_N;

% maximum amount of iterations for part 3
maxDepth3 = options.iterationsFindBorders;

%% compute connectivity and their angles

% get reduced size
r = size(Kred{1},1);

% transform samples to unit space
S_unit = transformToUnitSpace(S, Bounds);

% get list of edges
edges = getEdges(S_unit);

% compute the lengths of the edges in the unit space
distancesUnit = getEdgeLengths(edges, S_unit);

% compute largest angles of all edges
theta = computeLargestAngleEdges(edges, V);

% store, which edges are below threshold / inconsistent / possibly
% consistent
consistency = getConsistency(theta, angleConsistency, angleInconsistency, distancesUnit, minDistance);

% check if minimum angle criterion is fulfilled
minimumAngleFulfilled = any(consistency == 0);

% check if the longest edge between two inconsistent samples is below the threshold
maxDistanceFulfilled = max(distancesUnit(consistency == -1)) <= maxDistance;

% check whether maxDistanceFulfilled is empty (happens if there is no
% inconsistent edge)
if isempty(maxDistanceFulfilled)
    maxDistanceFulfilled = 1;
end

% dimension of the parameter space
dim = min(size(S_unit));     % assume that there are more samples than dimension

%% plot

set(0,'defaulttextInterpreter','latex')
set(groot,'defaultAxesTickLabelInterpreter','latex');

if options.visualize == true

    clf
    
    numEdges = size(edges,1);
    hold on
    
    plot([0,0], [0,0], 'Color', [161,218,180]./255, 'LineStyle', '-', 'LineWidth', 2)
    plot([0,0], [0,0], 'Color', [29,145,192]./255, 'LineStyle', '--', 'LineWidth', 2)
    plot([0,0], [0,0], 'Color', [8,29,88]./255, 'LineStyle', ':', 'LineWidth', 2)
    
    legend({'consistent', 'unknown', 'inconsistent'}, 'interpreter', 'latex', 'Orientation', 'horizontal')
    
    for i = 1:numEdges
        
        if dim == 2

            % plot edges of delaunay triangulation with color core for
            % consistency, inconsistency and unknown consistency
            if consistency(i) == 1
            plot(S(edges(i,1:2),1), S(edges(i,1:2),2), 'Color', [161,218,180]./255, 'LineStyle', '-', 'LineWidth', 2,'HandleVisibility','off')
            elseif consistency(i) == -1
            plot(S(edges(i,1:2),1), S(edges(i,1:2),2), 'Color', [8,29,88]./255, 'LineStyle', ':', 'LineWidth', 2,'HandleVisibility','off')
            else
            plot(S(edges(i,1:2),1), S(edges(i,1:2),2), 'Color', [29,145,192]./255, 'LineStyle', '--', 'LineWidth', 2,'HandleVisibility','off')
            end

        elseif dim == 3

            % plot edges of delaunay triangulation with color core for
            % consistency, inconsistency and unknown consistency
            if consistency(i) == 1
            plot3(S(edges(i,1:2),1), S(edges(i,1:2),2), S(edges(i,1:2),3), 'Color', [161,218,180]./255, 'LineStyle', '-', 'LineWidth', 2,'HandleVisibility','off')
            elseif consistency(i) == -1
            plot3(S(edges(i,1:2),1), S(edges(i,1:2),2), S(edges(i,1:2),3), 'Color', [8,29,88]./255, 'LineStyle', ':', 'LineWidth', 2,'HandleVisibility','off')
            else
            plot3(S(edges(i,1:2),1), S(edges(i,1:2),2), S(edges(i,1:2),3), 'Color', [29,145,192]./255, 'LineStyle', '--', 'LineWidth', 2,'HandleVisibility','off')
            end

        else

            warning('Visualization not possible for the parameter space dimension')

        end
    end
    
    if dim == 2
        
        % plot samples
        scatter(S(:,1), S(:,2), 50, [0,0,0], 'filled','HandleVisibility','off')

    elseif dim == 3

        % plot samples
        scatter3(S(:,1), S(:,2), S(:,3), 50, [0,0,0], 'filled','HandleVisibility','off')

        zlim([Bounds(1,3), Bounds(2,3)])

        % define the view on the parameter space
        view(30,20)

    else

        warning('Visualization not possible for the parameter space dimension')

    end
        
set(gcf, 'color', 'w')
set(gca, 'FontSize', 16)
 
end

%% Part 1: Adaptive Sampling

fprintf('\nPart 1: Adaptive Sampling\n\n')

% add samples as long as adaptive sampling is required
while minimumAngleFulfilled == false || maxDistanceFulfilled == false

    %% edge with unknown consistency and largest subspace angle

    % get edges with unknown consistency and their corresponding largest
    % subspace angles
    theta0 = theta(consistency == 0);
    edges0 = edges(consistency == 0, :);

    % compute location of new sample based on subspace angles
    [sAngle, oldNeighborsAngle, minimumAngleFulfilled] = ...
        getSampleLocationAngle(S, S_unit, Bounds, theta0, edges0, d_N); 

    if ~isempty(sAngle)     % check if a sample based on the angle criterion should be added

        % compute reduced matrices and basis
        [KrA,DrA,MrA,FrA,GrA,VrA] = addSample(sAngle, modelFun, MORmethod, r);

        % append information
        Kred = [Kred, KrA];  Dred = [Dred, DrA];  Mred = [Mred, MrA];
        Fred = [Fred, FrA];  Gred = [Gred, GrA];  V = [V, VrA];
        S = [S; sAngle];
        s_unit = transformToUnitSpace(sAngle, Bounds);
        S_unit = [S_unit; s_unit];
        
        % id of the new sample
        idNewSampleAngle = size(S,1);

        % distance between new sample and neighboring sample
        dist = norm(s_unit - S_unit(oldNeighborsAngle(1), :), 2);

        % check the consistency of the new largest-angle-sample
        [consistencies, angles] = getConsistencyAngleChange(oldNeighborsAngle, ...
            V, VrA, angleConsistency, dist, minDistance);

    end

    %% inconsistent edge with largest distance

    % get edges between inconsistent samples and their lengths
    distancesUnit_1 = distancesUnit(consistency == -1);
    edges_1 = edges(consistency == -1, :);

    % compute position of new sample based on distance criterion
    [sDistance, oldNeighborsDistance, maxDistanceFulfilledSkewEdge] = ...
        getSampleLocationDistance(S, S_unit, Bounds, distancesUnit_1, edges_1, d_N); 

    if ~isempty(sDistance) && ~maxDistanceFulfilled
              
        % compute reduced matrices and basis
        [KrD,DrD,MrD,FrD,GrD,VrD] = addSample(sDistance, modelFun, MORmethod, r);

        % append information
        Kred = [Kred, KrD];  Dred = [Dred, DrD];  Mred = [Mred, MrD];
        Fred = [Fred, FrD];  Gred = [Gred, GrD];  V = [V, VrD];
        S = [S; sDistance];
        s_unit = transformToUnitSpace(sDistance, Bounds);
        S_unit = [S_unit; s_unit];

        % id of the new sample
        idNewSampleDistance = size(S,1);

    end

    % update edges, theta, consistency and distances
    oldEdges = edges;
    edges = getEdges(S_unit);
    theta = computeLargestAngleNewEdges(oldEdges, edges, V, theta);
    distancesUnit = getEdgeLengths(edges, S_unit);
    consistency = getConsistency(theta, angleConsistency, angleInconsistency, distancesUnit, minDistance);

    % check whether sampling based on distance criterion must be stopped
    % because of skew edges
    if ~maxDistanceFulfilledSkewEdge 

        % if not, compute the maximum distances and check whether the
        % criterion is fulfilled
        maxDistanceFulfilled = max(distancesUnit(consistency == -1)) <= maxDistance;
    
        % check whether maxDistanceFulfilled is empty (happens if there is no
        % inconsistent edge)
        if isempty(maxDistanceFulfilled)
            maxDistanceFulfilled = 1;
        end

    else
        maxDistanceFulfilled = 1;
    end

    % update the value for consistency based on the change of the angle
    if ~isempty(sAngle)
        [consistency, createNewEdge] = updateConsistencyAngleChange(consistency, ...
            consistencies, edges, oldNeighborsAngle, idNewSampleAngle);

        % check if a new edge needs to be created
        if createNewEdge(1) == 1 || createNewEdge(2) == 1
            [edges, theta, consistency, distancesUnit] = updateQuantitiesNewEdge(createNewEdge, ...
                edges, theta, consistency, distancesUnit, V, S_unit, consistencies, ...
                oldNeighborsAngle, idNewSampleAngle);
        end
    end

    

%% plot

set(0,'defaulttextInterpreter','latex')
set(groot,'defaultAxesTickLabelInterpreter','latex');

if options.visualize == true

    clf
    
    numEdges = size(edges,1);
    hold on
    
    plot([0,0], [0,0], 'Color', [161,218,180]./255, 'LineStyle', '-', 'LineWidth', 2)
    plot([0,0], [0,0], 'Color', [29,145,192]./255, 'LineStyle', '--', 'LineWidth', 2)
    plot([0,0], [0,0], 'Color', [8,29,88]./255, 'LineStyle', ':', 'LineWidth', 2)
    
    legend({'consistent', 'unknown', 'inconsistent'}, 'interpreter', 'latex', 'Orientation', 'horizontal')
    
    for i = 1:numEdges
        
        if dim == 2

            % plot edges of delaunay triangulation with color core for
            % consistency, inconsistency and unknown consistency
            if consistency(i) == 1
            plot(S(edges(i,1:2),1), S(edges(i,1:2),2), 'Color', [161,218,180]./255, 'LineStyle', '-', 'LineWidth', 2,'HandleVisibility','off')
            elseif consistency(i) == -1
            plot(S(edges(i,1:2),1), S(edges(i,1:2),2), 'Color', [8,29,88]./255, 'LineStyle', ':', 'LineWidth', 2,'HandleVisibility','off')
            else
            plot(S(edges(i,1:2),1), S(edges(i,1:2),2), 'Color', [29,145,192]./255, 'LineStyle', '--', 'LineWidth', 2,'HandleVisibility','off')
            end

        elseif dim == 3

            % plot edges of delaunay triangulation with color core for
            % consistency, inconsistency and unknown consistency
            if consistency(i) == 1
            plot3(S(edges(i,1:2),1), S(edges(i,1:2),2), S(edges(i,1:2),3), 'Color', [161,218,180]./255, 'LineStyle', '-', 'LineWidth', 2,'HandleVisibility','off')
            elseif consistency(i) == -1
            plot3(S(edges(i,1:2),1), S(edges(i,1:2),2), S(edges(i,1:2),3), 'Color', [8,29,88]./255, 'LineStyle', ':', 'LineWidth', 2,'HandleVisibility','off')
            else
            plot3(S(edges(i,1:2),1), S(edges(i,1:2),2), S(edges(i,1:2),3), 'Color', [29,145,192]./255, 'LineStyle', '--', 'LineWidth', 2,'HandleVisibility','off')
            end

        else

            warning('Visualization not possible for the parameter space dimension')

        end
    end
    
    if dim == 2
        
        % plot samples
        scatter(S(:,1), S(:,2), 50, [0,0,0], 'filled','HandleVisibility','off')

    elseif dim == 3

        % plot samples
        scatter3(S(:,1), S(:,2), S(:,3), 50, [0,0,0], 'filled','HandleVisibility','off')

        zlim([Bounds(1,3), Bounds(2,3)])

        % define the view on the parameter space
        view(30,20)

    else

        warning('Visualization not possible for the parameter space dimension')

    end
        
set(gcf, 'color', 'w')
set(gca, 'FontSize', 16)
 
end

end

%% Part 2: Clustering

fprintf('Part 2: Clustering \n\n')

% Now all samples are either consistent with their neighbors or definitely
% inconsistent, so they can be clustered

classes = classifyDelaunay(edges, theta, angleConsistency);

%% Part 3a: fill each class with (dimension+1) samples

fprintf('Part 3: Find borders of consistent regions \n\n')

% idea: go over all samples and find the neighboring samples that are not
% part of the same class. By placing a new sample between them, (hopefully)
% the border between the classes is found. This is relevant, when there are
% not enough samples in a class (e.g. when there are less than the
% dimension + 1 and they do not span this dimension, i.e. two samples on a
% line in 2D)

% start iteration counter
round = 1;

% add samples as long as the maximum number of iterations is not reached
while round <= maxDepth3
    
    % (re)define sample counter
    smpl = 0;
                
    % loop over all samples
    while smpl < size(S, 1)
        
        % increase sample counter 
        smpl = smpl + 1;

        % get the class of this sample
        class = classes(smpl);

        % get the other sample(s) of this class
        samples = find(classes == class);

        % new samples are needed when the amount of samples is less than
        % the dimension or when they do not span the dimension
        if length(samples) < dim+1 || rank(S(samples, :)) < dim

            % get the neighbors of this sample
            [nghbrs, rows] = getNeighbors(smpl, edges);

            % find the other samples of this class in neighbors
            [~,locb] = ismember(samples, nghbrs);

            % delete neighbors that are also part of samples (id in
            % locb) -> we want to find the border to another class
            nghbrs(nonzeros(locb)) = [];
            rows(nonzeros(locb)) = [];

            % loop over all neighbors
            for ngh = 1:length(nghbrs)

                % place new sample between current sample and neighbor
                s = mean([S(smpl,:); S(nghbrs(ngh),:)]);

                % compute reduced matrices and basis
                [Kr,Dr,Mr,Fr,Gr,Vr] = addSample(s, modelFun, MORmethod, r);

                % append information
                Kred = [Kred, Kr];  Dred = [Dred, Dr];  Mred = [Mred, Mr];
                Fred = [Fred, Fr];  Gred = [Gred, Gr];  V = [V, Vr];
                S = [S; s];
                s_unit = transformToUnitSpace(s, Bounds);
                S_unit = [S_unit; s_unit];

            end % for neighbors

            % update edges, theta, and classes
            edges = getEdges(S_unit);
            theta = computeLargestAngleEdges(edges, V);
            classes = classifyDelaunay(edges, theta, angleConsistency);
             
        end % if amount of samples in this class is too small 
    end % loop over samples
    
    % increase the counter of rounds
    round = round + 1;
    
end % maximum number of iterations

%% Part 3b: Delete classes, where the borders were not found

% get class labels
classLabels = unique(classes);

% storage for samples that will be deleted
deleteSamples = [];
deleteClasses = [];

% delete classes, of which the borders were not found
for cl = 1:length(classLabels)

    % get sample(s) of this class
    samples = find(classes == classLabels(cl));
    
    if length(samples) < dim+1 && rank(S(samples, :)) < dim
        
        % delete those samples and the class
        deleteSamples = [deleteSamples; samples];
        deleteClasses = [deleteClasses, classLabels(cl)];
        
    end
end

% delete samples if required
if isempty(deleteSamples) == false

    fprintf('Deleting class(es)')
    disp(deleteClasses)
    
    % delete the corresponding information
    Kred(deleteSamples) = [];  Dred(deleteSamples) = [];  Mred(deleteSamples) = [];
    Fred(deleteSamples) = [];  Gred(deleteSamples) = [];  V(deleteSamples) = [];
    S(deleteSamples,:) = [];   S_unit(deleteSamples,:) = [];
    classes(deleteSamples) = [];
end

%% Part 4a: Fill each class with samples until minimal amount is reached

fprintf('Part 4: Fill clusters with too few samples \n\n')

% get assigned class labels and amount of samples in each class
classLabels = unique(classes);
amtPerClass = histc(classes, classLabels);

% add samples as long as there is a class with less samples than the
% minimal amount
while any(amtPerClass < minAmt)
    
    % loop over all classes
    for cl = 1:length(classLabels)
                
        % add samples if the amount of samples in this class is too small
        if amtPerClass(cl) < minAmt

            % get samples of this class
            S_cl = S(classes == classLabels(cl),:);
            S_unit_cl = S_unit(classes == classLabels(cl),:);

            % get corresponding reduced bases
            V_cl = V(classes == classLabels(cl));

            % get edges of delaunay triangulation of these samples
            edges_cl = getEdges(S_unit_cl);
            
            % sort edges by decreasing distance
            edges_cl = sortEdgesByDistance(edges_cl, S_unit_cl);
            
            for ed = 1:size(edges_cl,1)
                
                if amtPerClass(cl) < minAmt
            
                    % place new sample in the middle of this edge
                    s = mean([S_cl(edges_cl(ed,1),:); S_cl(edges_cl(ed,2),:)]);

                    % compute reduced matrices and basis
                    [Kr,Dr,Mr,Fr,Gr,Vr] = addSample(s, modelFun, MORmethod, r);

                    % compute largest subspace angle to samples of this edge
                    [~, angles] = checkConsistency(Vr, V_cl{edges_cl(ed,1)}, ...
                        V_cl{edges_cl(ed,2)}, 90, angleConsistency);

                    % check if the new sample is consistent
                    if angles(1,1) < angleConsistency || angles(2,1) < angleConsistency

                        % append information
                        Kred = [Kred, Kr];  Dred = [Dred, Dr];  Mred = [Mred, Mr];
                        Fred = [Fred, Fr];  Gred = [Gred, Gr];  V = [V, Vr];
                        S = [S; s];
                        s_unit = transformToUnitSpace(s, Bounds);
                        S_unit = [S_unit; s_unit];

                        % update classes & amounts
                        classes = [classes; cl];
                        amtPerClass(cl) = amtPerClass(cl) + 1;

                    end % if consistent
                end % if amount is too small
            end % for edges of this class
                
            % get assigned class labels and amount of samples in each class
            classLabels = unique(classes);
            amtPerClass = histc(classes, classLabels);
            
        end % if amount of samples in this class is too small
    end % for classes
end % while any amount per class is too small

%% Part 4b: Fill each class until the distance between consistent samples is below threshold

% update edges, theta, consistency and distances
oldEdges = edges;
edges = getEdges(S_unit);
theta = computeLargestAngleNewEdges(oldEdges, edges, V, theta);
distancesUnit = getEdgeLengths(edges, S_unit);
consistency = getConsistency(theta, angleConsistency, angleInconsistency, distancesUnit, minDistance);

% get consistent edges
edges1 = edges(consistency == 1, :);

% get the lengths of these edges in the unit space
distances1 = getEdgeLengths(edges1, S_unit);

% find the edges with too large distances
ed = find(distances1 > maxDistanceConsistency);

while ~isempty(ed)

    % loop over edges
    for i = ed'

        % place new sample in the middle of this edge
        s = mean([S(edges1(i,1),:); S(edges1(i,2),:)]);
    
        % compute reduced matrices and basis
        [Kr,Dr,Mr,Fr,Gr,Vr] = addSample(s, modelFun, MORmethod, r); 
    
        % compute largest subspace angle to samples of this edge
        [~, angles] = checkConsistency(Vr, V{edges1(i,1)}, ...
            V{edges1(i,2)}, 90, angleConsistency);
    
        % check if the new sample is consistent
        if angles(1,1) < angleConsistency || angles(2,1) < angleConsistency
    
            % append information
            Kred = [Kred, Kr];  Dred = [Dred, Dr];  Mred = [Mred, Mr];
            Fred = [Fred, Fr];  Gred = [Gred, Gr];  V = [V, Vr];
            S = [S; s];
            s_unit = transformToUnitSpace(s, Bounds);
            S_unit = [S_unit; s_unit];

            % get class of new sample
            cl = classes(edges1(i,1));
    
            % update classes & amounts
            classes = [classes; cl];
            amtPerClass(cl) = amtPerClass(cl) + 1;
    
        end % if consistent
    end

    % update edges, theta, consistency and distances
    oldEdges = edges;
    edges = getEdges(S_unit);
    theta = computeLargestAngleNewEdges(oldEdges, edges, V, theta);
    distancesUnit = getEdgeLengths(edges, S_unit);
    consistency = getConsistency(theta, angleConsistency, angleInconsistency, distancesUnit, minDistance);
    
    % get consistent edges
    edges1 = edges(consistency == 1, :);
    
    % get the lengths of these edges in the unit space
    distances1 = getEdgeLengths(edges1, S_unit);
    
    % find the edges with too large distances
    ed = find(distances1 > maxDistanceConsistency);

end

%% train classification model

% get classes in ascending order without gaps
[~,~,classes] = unique(classes);

% train on normalized input space as it will be called on that later
classificationModel = fitcknn(S_unit, classes);

%% perform transformation for each class

% get classes in ascending order without gaps
[~,~,classes] = unique(classes);

% get number of classes
numClasses = max(classes);

% initialize transformed reduced matrices and storage for samples of each class
K = cell(1, numClasses);    D = cell(1, numClasses);
M = cell(1, numClasses);    F = cell(1, numClasses);
G = cell(1, numClasses);    S_unit_classes = cell(1, numClasses);

for i = 1:numClasses
    
    % perform transformation of matrices
    [K{i}, D{i}, M{i}, F{i}, G{i}, ~, ~] = transform(Kred(1, classes == i), ...
        Dred(1, classes == i), Mred(1, classes == i), Fred(1, classes == i), ...
        Gred(1, classes == i), V(1, classes == i));
    
    % store samples that belong to this class separately
    S_unit_classes{i} = S_unit(classes == i, :);

end

                
