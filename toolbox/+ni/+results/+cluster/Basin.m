classdef Basin < ni.dataset.cluster.Basin & ni.results.internal.StatResults
	methods (Access = public)
		function T = table (this)
			T = table@ni.dataset.cluster.Basin(this);
			if ~isempty(T)
				T.Properties.VariableNames{strcmp(T.Properties.VariableNames, 'Value')} = char(this(1).clusterization.dataset.contrast.type);
			end
			T2 = table@ni.results.internal.StatResults(this);
			T = [T, T2];
		end
		
		function save (this, roiName)
			arguments
				this(1,1)		ni.results.cluster.Basin
				roiName(1,1)	string = string(missing)
			end

			if ismissing(roiName)
				roiName = sprintf("%s_basin%d.dscalar.nii", this.clusterization.dataset.name, this.id);
			end
			
			save@ni.dataset.cluster.Basin(this, roiName);
		end
	end
	
	methods (Access = protected)
		function p = getStats (this)
			peak = this(1).clusterization.peak([this.id]);
			computeStats(peak);
			p = cat(1, peak.p);
		end
	end
end