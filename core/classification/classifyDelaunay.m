function classes = classifyDelaunay(edges, angles, angleThreshold)

%--% Input
% edges: edges of the delaunay triangulation, each row contains the indices
% of the two points that are connected by this edge
% angles: vector of angles of each edge
% angleThreshold: maximum value the angle between two samples should have
% to be classified in the same group

%--% Output
% classes: cell with arrays containing the samples in the respective class

% author: Sebastian Resch-Schopper (sebastian.resch-schopper@tum.de)

%% Initializations

% get number of edges
numEdges = size(edges, 1);

% get number of samples
numSamples = max(max(edges));

% classes is an array storing the class number of each sample
classes = zeros(numSamples, 1);

% first sample belongs to first class
classes(1) = 1;

% keep track of amount of classes
classCounter = 1;

%% loop over edges and check which class the samples belong to

for i = 1:numEdges
    
    if angles(i) < angleThreshold   % samples of edge i belong to same class
        
        % check if both sample are assigned to different classes
        if classes(edges(i,1)) ~= 0 && classes(edges(i,2)) ~= 0 && ...
                classes(edges(i,1)) ~= classes(edges(i,2))
            
            % class of second sample is not required, change their label
            superfluousClass = classes(edges(i,2));
            
            % find the samples that were labeled with the wrong class
            wronglyLabeledSamples = find(classes == superfluousClass);
            
            % relabel them
            classes(wronglyLabeledSamples) = classes(edges(i,1)) * ones(length(wronglyLabeledSamples), 1);
                
        elseif classes(edges(i,1)) ~= 0

            % assign class of first sample to second sample
            classes(edges(i,2)) = classes(edges(i,1));
            
        elseif classes(edges(i,2)) ~= 0 
            
            % assign class of second sample to first sample
            classes(edges(i,1)) = classes(edges(i,2));
            
        else % new class
            
            % increase class Counter
            classCounter = classCounter + 1;
            
            % assign new class to both samples
            classes(edges(i,1)) = classCounter;
            classes(edges(i,2)) = classCounter;
            
        end
    end
end

%% go over all samples that do not have any consistent edge (have class 0)

for i = 1:size(classes, 1)
    
    if classes(i,1) == 0
        
        % increase class Counter
        classCounter = classCounter + 1;
        
        % assign sample to this new class
        classes(i,1) = classCounter;
        
    end
end
        

%% remove gaps in the labels of classes
[~,~,classes] = unique(classes);


