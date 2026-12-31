classdef SecondLevelCondition < ni.glm.predictor.Predictor
	methods
		function this = SecondLevelCondition (name)
			this = this@ni.glm.predictor.Predictor(ni.glm.predictor.PredictorType.Condition, name);
			if isa(name, 'ni.glm.predictor.SecondLevelCondition')
				this = name;
				return;
			end
			for i=1:length(this)
				%this(i).columnName = name(i);
			end
		end
	end
	
	methods (Access = protected)
		function column = getBasicModel (this, index)
			if any(index)
				column = ni.glm.dm.ColumnSet(this, double(index));
			else
				column = ni.glm.dm.ColumnSet.empty;
			end			
		end
	end
end
