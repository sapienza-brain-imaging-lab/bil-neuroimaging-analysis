classdef RsaModel < mixin.comparable
	properties (GetAccess = public, SetAccess = immutable)
		model
		predictors
	end

	properties (Access = public)
		centerPredictors(1,1)		logical = true
		intercept(1,1)				logical = true
	end

	properties (Access = private)
		modelSize
	end

	methods
		function this = RsaModel (model, predictors, arg)
			arguments
				model
				predictors(1,:)					string {mustBeValidVariableName} = string.empty
				arg.centerPredictors(1,1)		logical = true
				arg.intercept(1,1)				logical = true
			end

			if ischar(model)
				model = string(model);
			end
			if isstring(model)
				assert(isscalar(model), 'Value must be a scalar string.');
				model = str2func(model);
			end
			if isa(model, 'function_handle')
				[~, this.predictors, this.modelSize] = validateModel(model(1), predictors);
			else
				[this.model, this.predictors, this.modelSize] = validateModel(model, predictors);
			end
			this.model = model;
			this.centerPredictors = arg.centerPredictors;
			this.intercept = arg.intercept;
		end

		function [R, varargout] = estimate (this, rdm)
			arguments
				this(1,1)	ni.mvpa.RsaModel
				rdm(1,1)	ni.mvpa.RdmDataset
			end

			if length(this.modelSize) == 3
				assert(this.modelSize(1) == rdm.rdmSpec.numLabels, "Invalid dataset dimensions: must have %d labels but has %d.", this.modelSize(1), rdm.rdmSpec.numLabels);
			else
				assert(this.modelSize(1) == rdm.dim(1), "Invalid dataset dimensions: must have %d rows but has %d.", this.modelSize(1), rdm.dim(1));
			end

			Y = value(rdm.data);
			if isa(this.model, 'function_handle')
				k = this.modelSize(end);
				p = rdm.dim(2);
				beta = zeros(k, p);
				T = zeros(k, p);
				df = 0;
				for i=1:p
					X = evaluateModel(this, i);
					[beta(:,i), T(:,i), df] = computeRegression(this, X, Y(:,i), nargout > 1);
				end
			else
				X = resizeModel(this.model, this.modelSize);
				[beta, T, df] = computeRegression(this, X, Y, nargout > 1);
			end

			R = ni.dataset.Dataset(ni.types.dimensions.Maps(this.predictors), rdm.space, beta);
			if nargout > 1
				varargout{1} = ni.dataset.Dataset(ni.types.dimensions.Maps(this.predictors), rdm.space, T);
			end
			if nargout > 2
				varargout{2} = df;
			end
		end
	end

	methods (Access = private)
		function X = evaluateModel (this, index)
			X = this.model(index);
			if istable(X)
				X = table2array(X);
			end
			mustBeNumeric(X);
			mustBeReal(X);
			[r,c] = size(X, 1:2);
			X = reshape(X, r, c, []);
			n = size(X,3);
			if r == c		% Symmetric square matrix
				msize = [r, c, n];
			else
				assert(n == 1, "Invalid dimensions of model.");
				msize = [r, n];
			end
			assert(isequal(this.modelSize, msize), "Invalid dimensions of model.");
			X = resizeModel(X, this.modelSize);
		end

		function [beta, T, df] = computeRegression (this, X, Y, ttest)
			rows = all(isfinite(X),2);
			X = X(rows,:);
			Y = Y(rows,:);

			if this.centerPredictors		% Mean-center the predictors
				X = X - mean(X,1);
			end
			if this.intercept	% Add constant term
				X(:,end+1) = 1;
			end
			[n, k] = size(X);

			beta = X \ Y;
			if ttest
				residuals = Y - X * beta;				% Residuals
				mse = sum(residuals.^2,1) / (n - k);	% Mean Squared Error
				se = sqrt(diag(inv(X' * X)) * mse);		% Standard Errors
				T = beta ./ se;							% T test
			else
				T = NaN(k, size(Y,2));
			end
			if this.intercept
				beta(end,:) = [];
				T(end,:) = [];
			end
			df = n - k;
		end
	end
end

function [model, names, msize] = validateModel (model, names)
	if istable(model)
		tableNames = string(model.Properties.VariableNames);
		model = table2array(model);
	else
		tableNames = string.empty;
	end

	mustBeNumeric(model);
	mustBeReal(model);
	[r,c] = size(model, 1:2);
	model = reshape(model, r, c, []);
	n = size(model,3);
	if r == c		% Symmetric square matrix
		for i=1:size(model,3)
			assert(isequaln(model(:,:,i), model(:,:,i)'), "The model must be a symmetric numeric matrix.");
			assert(all(diag(model(:,:,i)) == 0), "The model matrix must have zeros in its main diagonal.");
		end
		msize = [r, c, n];
	else
		assert(n == 1, "Invalid dimensions of model.");
		n = c;
		msize = [r, n];
	end

	if isempty(names) && isempty(tableNames)
		names = "Predictor" + (1:n);
	elseif isempty(names)
		names = tableNames;
	elseif length(names) ~= n
		error("There are %d predictors in the model but you specified %d predictor names.", n, length(names));
	end
end

function X = resizeModel (X, modelSize)
	if length(modelSize) == 3
		idx = tril(true(modelSize(1)),-1);
		X = reshape(X, [], modelSize(3));
		X = X(idx,:);
	end
end