function computeAccuracy(ROM, testFile, Bounds)

normalize = true;

% define the types of matrices that are stored
TP = strings(1,3);
TP(1) = 'Panzer';
TP(2) = 'Cholesky';
TP(3) = 'exp';

% define the types of interpolation/regression methods that will be used
MTHD = strings(1,3);
MTHD(1) = 'PolyReg';
MTHD(2) = 'RBF';
MTHD(3) = 'Kriging';

for tp = 1:3               % iterate over type of matrices
    for mthd = 1:3         % iterate over regression/interpolation methods

        % get name of training data
        nm = strcat(ROM, '_', TP(tp));
        disp(nm)

        % number of variants per method
        if strcmp(MTHD(mthd), 'Kriging')
            numVariants = 21;
        elseif strcmp(MTHD(mthd), 'RBF')
            numVariants = 4;
        elseif strcmp(MTHD(mthd), 'PolyReg')
            numVariants = 5;
        elseif strcmp(MTHD(mthd), 'Spline')
            numVariants = 1;
        else
            error('Undefined Method!')
        end
        
        % clear name of training files, types, methods and options as they
        % will be redefined
        clear Tr_name type method options

        % define training files
        for iter = 1:numVariants
            Tr_name{iter} = strcat(nm, '.mat');
        end

        % type of the matrices in the training data
        if strcmp(TP(tp), 'Panzer')

            for iter = 1:numVariants
                type{iter} = 'triu';
            end

        elseif strcmp(TP(tp), 'Cholesky')

            for iter = 1:numVariants
                type{iter} = 'chol';
            end

        elseif strcmp(TP(tp), 'exp')

            for iter = 1:numVariants
                type{iter} = 'exp';
            end
        end

        % method for the interpolation/regression
        for iter = 1:numVariants
            method{iter} = MTHD(mthd);
        end

        %% options for methods

        if strcmp(MTHD(mthd), 'PolyReg')

            options{1} = struct('order', 2);
            options{2} = struct('order', 3);
            options{3} = struct('order', 4);
            options{4} = struct('order', 5);
            options{5} = struct('order', 6);

        elseif strcmp(MTHD(mthd), 'Kriging')

            dmsn = size(Bounds, 2);

            % regpoly0, all correlations
            options{1} = struct('regr', @regpoly0, 'corr', @correxp, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{2} = struct('regr', @regpoly0, 'corr', @correxpg, 'theta0', 0.1*ones(1, dmsn+1), ...
                'lob', 1e-2*ones(1, dmsn+1), 'upb', 1e2*ones(1, dmsn+1), 'maxIter', 100);
            options{3} = struct('regr', @regpoly0, 'corr', @corrgauss, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{4} = struct('regr', @regpoly0, 'corr', @corrlin, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{5} = struct('regr', @regpoly0, 'corr', @correxp, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{6} = struct('regr', @regpoly0, 'corr', @corrspherical, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{7} = struct('regr', @regpoly0, 'corr', @corrspline, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);

            % regpoly1, all correlations
            options{8} = struct('regr', @regpoly1, 'corr', @correxp, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{9} = struct('regr', @regpoly1, 'corr', @correxpg, 'theta0', 0.1*ones(1, dmsn+1), ...
                'lob', 1e-2*ones(1, dmsn+1), 'upb', 1e2*ones(1, dmsn+1), 'maxIter', 100);
            options{10} = struct('regr', @regpoly1, 'corr', @corrgauss, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{11} = struct('regr', @regpoly1, 'corr', @corrlin, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{12} = struct('regr', @regpoly1, 'corr', @correxp, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{13} = struct('regr', @regpoly1, 'corr', @corrspherical, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{14} = struct('regr', @regpoly1, 'corr', @corrspline, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);

            % regpoly2, all correlations
            options{15} = struct('regr', @regpoly2, 'corr', @correxp, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{16} = struct('regr', @regpoly2, 'corr', @correxpg, 'theta0', 0.1*ones(1, dmsn+1), ...
                'lob', 1e-2*ones(1, dmsn+1), 'upb', 1e2*ones(1, dmsn+1), 'maxIter', 100);
            options{17} = struct('regr', @regpoly2, 'corr', @corrgauss, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{18} = struct('regr', @regpoly2, 'corr', @corrlin, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{19} = struct('regr', @regpoly2, 'corr', @correxp, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{20} = struct('regr', @regpoly2, 'corr', @corrspherical, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);
            options{21} = struct('regr', @regpoly2, 'corr', @corrspline, 'theta0', 0.1*ones(1, dmsn), ...
                'lob', 1e-2*ones(1, dmsn), 'upb', 1e2*ones(1, dmsn), 'maxIter', 100);

        elseif strcmp(MTHD(mthd), 'RBF')

            options{1} = struct('rbf', @gaussRBF, 'eps', 0.1, 'lob', 1e-2, 'upb', 1e2, 'maxIter', 100);
            options{2} = struct('rbf', @matern1RBF, 'eps', 0.1, 'lob', 1e-2, 'upb', 1e2, 'maxIter', 100);
            options{3} = struct('rbf', @matern2RBF, 'eps', 0.1, 'lob', 1e-2, 'upb', 1e2, 'maxIter', 100);
            options{4} = struct('rbf', @matern3RBF, 'eps', 0.1, 'lob', 1e-2, 'upb', 1e2, 'maxIter', 100);

        elseif strcmp(MTHD(mthd), 'Spline')

            options{1} = [];
        end

%% load data and extract variables

        % test data
        Te = load(testFile);

        % training data
        Tr = cell(1, length(Tr_name));

        for i = 1:length(Tr_name)

            Tr{i} = load(Tr_name{i});

        end

%% get reference solution from test data

        % make sure the test data has the expected format
        if size(Te.S, 1) < size(Te.S, 2)

            Te.S = Te.S';
        end

        n_p = size(Te.S, 1);

        y_Te = Te.y;
        omega = Te.omega;

%% fit interpolation/regression models

        clear fitTime predictTime solveTime

        y = cell(1,length(Tr));

        fitTime = zeros(1, length(Tr));
        predictTime = zeros(1, length(Tr));
        solveTime = zeros(1, length(Tr));

        for i = 1:length(Tr)

            % make sure test data has right format (samples row-wise)
            if size(Tr{i}.S, 1) < size(Tr{i}.S, 2)

                Tr{i}.S = Tr{i}.S';

            end

            % normalize input to unit interval [0,1]
            if normalize == true

                S = zeros(size(Tr{i}.S));

                for k = 1:size(Tr{i}.S, 1)
                    for l = 1:size(Tr{i}.S, 2)

                        S(k,l) = (Tr{i}.S(k,l) - Bounds(1,l)) / (Bounds(2,l) - Bounds(1,l));

                    end
                end
            else

                S = Tr{i}.S;

            end

            fprintf('fitting surrogate model ... \n')
            tic
            
            fittingFailed = false;
            
            try

            % fit models
            [Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, Y_K_MinMax, Y_D_MinMax, Y_M_MinMax, ...
                    Y_F_MinMax, Y_G_MinMax] = SysMdls(S, Tr{i}.K, Tr{i}.D, ...
                    Tr{i}.M, Tr{i}.F, Tr{i}.G, method{i}, options{i} , normalize);
                
            catch
                
                fittingFailed = true;
                
            end

             fitTime(i) = toc;

%% Predict Reduced Operators

            % normalize test input
            if normalize == true

                S_Te = zeros(size(Te.S));

                for k = 1:size(Te.S, 1)
                    for l = 1:size(Te.S, 2)

                        S_Te(k,l) = (Te.S(k,l) - Bounds(1,l)) / (Bounds(2,l) - Bounds(1,l));

                    end
                end
            else

                S_Te = Te.S;

            end  

            if fittingFailed == false

                fprintf('predicting reduced system ... \n')
                tic
            
                if normalize == true

                    [K, D, M, F, G] = predictSys(S_Te, Mdl_K, Mdl_D, Mdl_M, Mdl_F, ...
                        Mdl_G, method{i}, Y_K_MinMax, Y_D_MinMax, Y_M_MinMax, ...
                        Y_F_MinMax, Y_G_MinMax);

                else

                    [K, D, M, F, G] = predictSys(S_Te, Mdl_K, Mdl_D, Mdl_M, Mdl_F, ...
                        Mdl_G, method{i});

                end

                predictTime(i) = toc;

                fprintf('solving predicted system ... \n')
                tic

                if strcmp(type{i}, 'exp')

                    y{i} = solveSystem(K, D, M, F, G, omega, type{i}, Tr{i}.K_ref_sqrtm, ...
                        Tr{i}.D_ref_sqrtm, Tr{i}.M_ref_sqrtm, Tr{i}.F_ref, Tr{i}.G_ref);
                else

                    y{i} = solveSystem(K, D, M, F, G, omega, type{i});

                end

                solveTime(i) = toc;
                
            else
                
                predictTime(i) = 0;
                solveTime(i) = 0;
                y{i} = zeros(size(y_Te));
              
            end
        end

        % clear metrics as they will be computed now
        clear meanRelError H_inf H_inf_rel H2 H2_rel H_inf_L_inf H_inf_rel_L_inf
        clear H2_L2 H2_rel_L2

%% mean relative error

        meanRelError = cell(1, length(Tr));

        for i = 1:length(Tr)

            % mean along all frequencies (mean(., 2)) and permute indices to have
            % 2D array instead of 3D with useless second index (where mean was
            % taken)
            meanRelError{i} = permute(mean(abs(abs(y{i}) - abs(y_Te))./abs(y_Te), 2), [1, 3, 2]);

        end

%% (relative) H infinity norm

        H_inf = cell(1, length(Tr));
        H_inf_rel = cell(1, length(Tr));

        for i = 1:length(Tr)

            H_inf{i} = zeros(1, n_p);
            H_inf_rel{i} = zeros(1, n_p);

            for j = 1:n_p

                H_inf{i}(j) = -Inf;
                H_inf_rel{i}(j) = -Inf;

                for om = 1:length(omega)

                    H_inf_j = norm(y{i}(:,om,j) - y_Te(:,om,j), 2);
                    if H_inf_j > H_inf{i}(j)

                        H_inf{i}(j) = H_inf_j;
                    end

                    H_inf_rel_j = norm(y{i}(:,om,j) - y_Te(:,om,j), 2)/norm(y_Te(:,om,j), 2);
                    if H_inf_rel_j > H_inf_rel{i}(j)

                        H_inf_rel{i}(j) = H_inf_rel_j;
                    end

                end
            end 

        end

%% (relative) H2 norm

        H2 = cell(1, length(Tr));
        H2_rel = cell(1, length(Tr));

        for i = 1:length(Tr)

            H2{i} = zeros(1, n_p);
            H2_rel{i} = zeros(1, n_p);

            Fro = zeros(length(omega), n_p);
            Fro_y_Te = zeros(length(omega), n_p);

            for j = 1:n_p      
                for k = 1:length(omega)

                    Fro(k,j) = norm(y{i}(:,k,j) - y_Te(:,k,j), 'fro')^2;
                    Fro_y_Te(k,j) = norm(y_Te(:,k,j), 'fro')^2;

                end

                H2{i}(j) = sqrt( (0.5/pi) * trapz(omega, Fro(:,j)));
                H2_rel{i}(j) = H2{i}(j) / sqrt( (0.5/pi) * trapz(omega, Fro_y_Te(:,j)));

            end
        end

%% H_inf-L_inf norm

        H_inf_L_inf  = zeros(1, length(Tr));
        H_inf_rel_L_inf = zeros(1, length(Tr));

        for i = 1:length(Tr)

            H_inf_L_inf(i) = max(H_inf{i});
            H_inf_rel_L_inf(i) = max(H_inf_rel{i});
        end

%% H2-L2 norm

        H2_L2 = zeros(1, length(Tr));
        H2_rel_L2 = zeros(1, length(Tr));

        for i = 1:length(Tr)

            H2_L2(i) = mean(H2{i});
            H2_rel_L2(i) = mean(H2_rel{i});

        end

%% save

        saveName = strcat(nm, '_', MTHD(mthd), '.mat');

        save(saveName, 'fitTime', 'predictTime', 'solveTime', 'meanRelError', 'H_inf', ...
            'H_inf_rel', 'H2', 'H2_rel', 'H_inf_L_inf', 'H_inf_rel_L_inf', 'testFile', ...
            'Tr_name', 'Bounds', 'method', 'normalize', 'omega', 'options', ...
            'S', 'S_Te', 'type')

    end % for mthd
end % for tp