classdef RegressorSet < ni.glm.predictor.Predictor
	properties (Access = private)
		regressorName
	end
	
	methods
		function this = RegressorSet (name, arg)
			arguments
				name
				arg.regressorName(1,:)	string = string.empty
				arg.ofInterest(1,:)		logical = true
				arg.derivative1(1,1)	logical = false
				arg.power2(1,1)			logical = false
			end
			
			this = this@ni.glm.predictor.Predictor(ni.glm.predictor.PredictorType.RegressorSet, name, arg.ofInterest);
			if isa(name, 'ni.glm.predictor.RegressorSet')
				this = name;
				return;
			end				
			for i=1:length(this)
				if isempty(arg.regressorName)
					this(i).columnName = "";
					this(i).regressorName = name;
				else
					this(i).columnName = "_" + arg.regressorName;
					this(i).regressorName = arg.regressorName;
				end

				% Names of fMRIPrep confounds
				suffix = ["", "_derivative1", "_power2", "_derivative1_power2"];
				suffix = suffix([true, arg.derivative1, arg.power2, arg.derivative1 && arg.power2]);
				this(i).columnName = reshape(this(i).columnName' + suffix, 1, []);
				this(i).regressorName = reshape(this(i).regressorName' + suffix, 1, []);
			end
		end
	end
	
	methods (Access = protected)
		function column = getBasicModel (this, value)
			valid = ~any(isnan(value),1) & any(diff(value,1,1));
			if any(valid)
				value = value(:, valid);
				value = value - mean(value,1);
				this.regressorName = this.regressorName(valid);
				this.columnName = this.columnName(valid);
				column = ni.glm.dm.ColumnSet(this, value);
			else
				column = ni.glm.dm.ColumnSet.empty;
			end
		end
		
		function column = getFmriModel (this, ~, prot, ~)
			if this.ofInterest
				[ex,idx] = ismember(this.regressorName, prot.regressor.name);
				value = prot.regressor.value(:, idx(ex));
			else
				[ex,idx] = ismember(this.regressorName, prot.confound.name);
				value = prot.confound.value(:, idx(ex));
			end
			this.regressorName = this.regressorName(ex);
			this.columnName = this.columnName(ex);
			column = getBasicModel(this, value);
		end
	end
end
