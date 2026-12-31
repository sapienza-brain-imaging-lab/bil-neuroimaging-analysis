classdef MvpaDataset
	properties (GetAccess = public, SetAccess = private)
		numObservations(1,1)	double
		numElements(1,1)		double
		numLabels(1,1)			double
		numFolds(1,1)			double
		labels(1,:)				string
	end

	properties (GetAccess = public, SetAccess = private, Dependent)
		data
		residuals
	end

	properties (GetAccess = public, SetAccess = private)
		df(1,:)					double = NaN	% One value per matrix of residuals
	end

	properties (GetAccess = public, SetAccess = private)
		labelIndices(:,1)		double
		foldIndices(:,1)		double
	end

	properties (GetAccess = private, SetAccess = private)
		hasDataset(1,1)			logical
		dataset
		hasResidualDataset(1,1)	logical
		prResiduals
	end

	methods
		function this = MvpaDataset (dat, options)
			arguments
				dat
				options.labels(:,:)		string
				options.folds(:,1)		double {mustBeInteger, mustBePositive}
				options.autofold(1,1)	logical = false
				options.residuals
				options.df(1,1)			double {mustBePositive, mustBeFinite}
			end

			if isnumeric(dat)
				if ~ismatrix(dat)
					log.error('DATA should be a 2D observation-by-element matrix.');
				end
				this.hasDataset = false;
				this.dataset = dat;
				this.numObservations = size(dat,1);
				this.numElements = size(dat, 2);
				[this.labels, this.labelIndices] = checkLabels(this, options);
				[this.foldIndices, this.numFolds] = checkFolds (this, options);
				[this.prResiduals, this.hasResidualDataset, this.df] = checkResiduals(this, options);
			elseif isa(dat, 'ni.types.Dataset')
				if ~isscalar(dat) || ~isMap(dat)
					log.error('DATA should be a dataset containing named maps.');
				end
				dat = getDataset(dat);
				this.hasDataset = true;
				this.dataset = dat;
				this.numObservations = dat.dim(1);
				this.numElements = dat.dim(2);
				[this.labels, this.labelIndices] = checkLabels(this, options);
				[this.foldIndices, this.numFolds] = checkFolds (this, options);
				[this.prResiduals, this.hasResidualDataset, this.df] = checkResiduals(this, options);
			elseif isa(dat, 'ni.results.Results')
				this = fromResults(this, dat, options);
			else
				error('The first argument must be a numeric matrix, a dataset, or a results object.');
			end
			this.numLabels = length(this.labels);
		end

		function data = get.data (this)
			if this.hasDataset
				data = this.dataset.data;
			else
				data = this.dataset;
			end
		end

		function data = get.residuals (this)
			if this.hasResidualDataset
				if isscalar(this.prResiduals)
					data = this.prResiduals.data;
				else
					data = {this.prResiduals.data};
				end
			else
				data = this.prResiduals;
			end
		end

		data = averagePatterns (this, options)
		RDM = rdm (this, options)
	end

	methods (Access = private)
		function [labels, labelIndices] = checkLabels (this, options)
			if isfield(options, 'labels')
				if ~isvector(options.labels)
					log.error('LABELS must be a vector of observation labels.');
				end
				if length(options.labels) ~= this.numObservations
					log.error('The LABELS vector must contain one element per observation.');
				end
				[labels, ~, labelIndices] = unique(options.labels);
			elseif this.hasDataset
				labels = string([this.dataset.rows.map.name])';
				[labels, ~, labelIndices] = unique(labels);
			else
				labels = string(1:this.numObservations);
				labelIndices = 1:length(labels);
			end
		end

		function [foldIndices, numFolds] = checkFolds (this, options)
			if isfield(options, 'folds')
				if length(options.folds) ~= this.numObservations
					log.error('The FOLDS array should contain one element per observation.');
				end
				if options.autofold
					log.warn('AUTOFOLD ignored since you explicitly specified a FOLDS array.');
				end
				[uniqueFolds, ~, foldIndices] = unique(options.folds);
				numFolds = length(uniqueFolds);
			elseif options.autofold
				[foldIndices, numFolds] = automatic_folding(this.labelIndices);
			else
				foldIndices = ones(this.numObservations, 1);
				numFolds = 1;
			end
		end

		function [residuals, isDataset, df] = checkResiduals (this, options)
			if isfield(options, 'residuals')
				if isnumeric(options.residuals)
					if ~ismatrix(options.residuals) || size(options.residuals,2) ~= this.numElements
						log.error('RESIDUALS must be a matrix with a column for each dataset element.');
					end
					residuals = options.residuals;
					isDataset = false;
					df = size(residuals,1) - 1;
				elseif iscell(options.residuals)
					if ~isvector(options.residuals) || length(options.residuals) ~= this.numFolds
						log.error('RESIDUALS must be a cell array with one element for each dataset fold.');
					end
					for i=1:length(options.residuals)
						if ~isnumeric(options.residuals{i}) || ~ismatrix(options.residuals{i}) || size(options.residuals{i},2) ~= this.numElements
							log.error('Each element of RESIDUALS must be a matrix with a column for each dataset element.');
						end
					end
					residuals = options.residuals(:)';
					isDataset = false;
					df = cellfun(@(x)size(x,1), residuals) - 1;
				elseif isa(options.residuals, 'ni.types.Dataset')
					if ~isscalar(options.residuals) && (~isvector(options.residuals) || length(options.residuals) ~= this.numFolds)
						log.error('RESIDUALS must be a dataset array with one element for each dataset fold.');
					end
					residuals = getDataset(options.residuals(:)');
					isDataset = true;
					if ~all(arrayfun(@(x)x.dim(2), residuals) == this.numElements)
						log.error('RESIDUALS must be a dataset or array of datasets with a column for each dataset element.');
					end
					df = arrayfun(@(x)x.dim(1), residuals) - 1;
				else
					error('RESIDUALS must be a numeric matrix, a cell array of matrices, or a dataset.');
				end
				if isfield(options, 'df')
					df(:) = options.df;
				end
			else
				residuals = [];
				isDataset = false;
				df = NaN;
			end
		end
	end

	methods (Access = private)
		this = fromResults (this, dat, options)
	end
end
