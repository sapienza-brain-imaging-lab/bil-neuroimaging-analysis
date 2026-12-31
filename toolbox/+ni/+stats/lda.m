classdef lda < matlab.mixin.Copyable
	%LDA          Linear discriminant analysis
	%
	% Use:
	% model = ni.stats.lda(traindata, trainresponse)
	% traindata      = predictor data (variables in columns, observations in rows)
	% trainresponse  = target variable (class labels, as strings or numbers, one per observation)
	%
	% testresponse = predict(model, testdata)
	% testdata       = test data (variables in columns, observations in rows)
	% testresponse   = class labels assigned to test data
	%
	% Properties:
	% The 'shrinkCovariance' property, when set to true, uses the optimal-shrinkage covariance
	% estimator described in Ledoit and Wolf (2003) to ensure invertibility
	% and improve the stability of the covariance estimate, especially when
	% the number of observations is smaller than the number of variables.
	
	% Code by Will Dwinnell and Deniz Sevis
	% http://matlabdatamining.blogspot.it/2010/12/linear-discriminant-analysis-lda.html
	
	properties (GetAccess = public, SetAccess = private)
		numFeatures = 0
	end
	
	properties (Access = public)
		shrinkCovariance(1,1)		logical = false
	end
	
	properties (GetAccess = public, SetAccess = private)
		classLabel					= string.empty
		weight
	end
	
	methods
		function this = lda (varargin)
			if nargin
				fit(this, varargin{:});
			end
		end
		
		function fit (this, trainData, trainResponse)
			arguments
				this(1,1)			ni.stats.lda
				trainData(:,:)		double {mustBeReal, mustBeFinite}
				trainResponse(:,1)
			end
			
			% Check labels
			if ischar(trainResponse) || iscellstr(trainResponse) || isstring(trainResponse)
				trainResponse = string(trainResponse);
			elseif isnumeric(trainResponse)
				mustBeReal(trainResponse);
				mustBeFinite(trainResponse);
			else
				error('Invalid class labels: must be numeric or strings.');
			end
			
			% Determine size of input data
			[n, k] = size(trainData);
			assert(length(trainResponse) == n, 'Matrix dimensions must agree.');
			this.numFeatures = k;
			
			% Discover and count unique class labels
			[this.classLabel, ~, classIdx] = unique(trainResponse);
			k = length(this.classLabel);
			
			% Initialize
			nGroup     = accumarray(classIdx(:), 1);				% Group counts
			groupMean  = NaN(k, this.numFeatures);					% Group sample means
			pooledCov  = zeros(this.numFeatures, this.numFeatures);	% Pooled covariance
			this.weight= NaN(k, this.numFeatures+1);				% Model coefficients
			
			% Loop over classes to perform intermediate calculations
			warnStatus = warning('off', 'MATLAB:illConditionedMatrix');
			warning('off', 'MATLAB:nearlySingularMatrix');
			for i = 1:k
				% Establish location and size of each class
				group = (classIdx == i);
				
				% Calculate group mean vectors
				groupMean(i,:) = mean(trainData(group,:));
				
				% Calculate covariance matrix
				if this.shrinkCovariance
					covMatrix = ni.stats.covariance(trainData(group,:));
				else
					covMatrix = cov(trainData(group,:));
				end
				
				% Accumulate pooled covariance information
				pooledCov = pooledCov + ((nGroup(i) - 1) / (n - k)) .* covMatrix;
			end
			
			% Assign prior probabilities
			% Use uniform prior probabilities
			priorProb = ones(1,k) / k;
			
			% Loop over classes to calculate linear discriminant coefficients
			for i = 1:k
				% Intermediate calculation for efficiency
				% This replaces:  GroupMean(g,:) * inv(PooledCov)
				temp = groupMean(i,:) / pooledCov;
				
				% Constant
				this.weight(i,1) = -0.5 * temp * groupMean(i,:)' + log(priorProb(i));
				
				% Linear
				this.weight(i,2:end) = temp;
			end
			
			warning(warnStatus);
		end
		
		function testResponse = predict (this, testData)
			% Predict test data
			testResponse = [ones(size(testData,1),1), testData] * this.weight';
			[~,testResponse] = max(testResponse, [], 2);
			testResponse = this.classLabel(testResponse);
		end
	end
end

