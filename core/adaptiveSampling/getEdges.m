function ed = getEdges(S)

%--% Input
% S: sample points (one point per row)

%--% Output
% ed: lsit of edges

% author: Sebastian Resch-Schopper (sebastian.resch-schopper@tum.de)

%% get dimension of S

dimension = size(S,2);

%% case 1D: connect neighboring samples

if dimension == 1
    
    % create list of ids
    ids = 1:size(S,1);
    
    % extend parameter values by ids
    S_ids = [S, ids'];
    
    % sort
    S_ids = sortrows(S_ids);
    
    % initialize array with edges
    ed = zeros(size(S,1)-1, 2);
    
    for i = 1:size(ed,1)
        
        ed(i,:) = [S_ids(i,2), S_ids(i+1,2)];
    end

%% 2D or higher-dimensional: delaunay triangulation

elseif dimension == 2 || dimension == 3

    % compute delaunay triangulation
    DT = delaunayTriangulation(S);

    % compute edges
    ed = edges(DT);
    
else
    
    % compute N-D delaunay Triangulation
    T = delaunayn(S);
    
    % initialize the storage for the edges
    ed = [];
    
    % iterate over all Qhulls
    for i = 1:size(T, 1)
        
        % sort the nodes of this Qhull
        t = sort(T(i,:));
        
        % compute all combinations with 2 elements
        c = nchoosek(t, 2);
        
        % add these combinations to the list of edges
        ed = [ed; c];
        
    end
    
    % remove duplicate edges
    ed = unique(ed, 'rows');
    
end

end % function


               

