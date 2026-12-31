classdef ParametricModulation < ni.glm.predictor.Predictor
	properties (Access = public)
		order(1,1)			double {mustBeInteger, mustBePositive} = 1
		meanCentering(1,1)	logical = true
	end
	
	properties (Access = private)
		bfSuffix(1,:)		string = ""
	end
	
	methods
		function this = ParametricModulation (varargin)
			if ~nargin
				varargin = {'parameter'};
			end
			this = this@ni.glm.predictor.Predictor(ni.glm.predictor.PredictorType.ParametricModulation, varargin{:});
			for i=1:length(this)
				this(i) = configure(this(i));
			end
		end

		function this = copy (this, name)
			arguments
				this(1,:)	ni.glm.predictor.ParametricModulation
				name(1,:)	string = string.empty
			end

			if ~isempty(name)
				assert(length(this) == length(name), 'Matrix dimensions must agree.');
				for i=1:length(this)
					newObj = ni.glm.predictor.ParametricModulation(name(i), this(i).ofInterest);
					newObj.order = this(i).order;
					newObj.meanCentering = this(i).meanCentering;
					newObj = configure(newObj, this(i).bfSuffix);
					this(i) = newObj;
				end
			end
		end
	end
	
	methods (Access = ?ni.glm.predictor.Condition)
		function this = configure (this, bfSuffix)
			if nargin > 1
				this.bfSuffix = bfSuffix;
			end
			if this.order == 1
				this.columnName = this.bfSuffix;
			else
				this.columnName = reshape("Power" + (1:this.order) + this.bfSuffix', 1, []);
			end
		end
	end
	
	methods (Access = protected)
		function column = getFmriModel (~, ~, ~, ~)
			column = [];
		end
	end
end