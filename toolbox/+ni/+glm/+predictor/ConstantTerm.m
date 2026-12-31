classdef ConstantTerm < ni.glm.predictor.Predictor	
	methods
		function this = ConstantTerm (varargin)
			if ~nargin
				varargin = {'constant'};
			end
			this = this@ni.glm.predictor.Predictor(ni.glm.predictor.PredictorType.ConstantTerm, varargin{:});
			this.ofInterest = false;
		end
	end
	
	methods (Access = protected)
		function column = getBasicModel (this, value)
			column = ni.glm.dm.ColumnSet(this, ones(size(value,1),1));
		end

		function column = getFmriModel (this, data, ~, ~)
			column = ni.glm.dm.ColumnSet(this, ones(data.numFrames - data.startFrames,1));
		end
	end
end
