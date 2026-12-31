classdef Cluster < ni.dataset.cluster.Cluster & ni.results.internal.StatResults
	methods (Access = public)
		function T = table (this)
			T = table@ni.dataset.cluster.Cluster(this);
			if ~isempty(T)
				T.Properties.VariableNames{strcmp(T.Properties.VariableNames, 'Value')} = char(this(1).clusterization.dataset.contrast.type);
			end
			T2 = table@ni.results.internal.StatResults(this);
			T2.FdrP = [];
			T = [T, T2];
		end
		
		function save (this, roiName)
			arguments
				this(1,1)		ni.results.cluster.Cluster
				roiName(1,1)	string = string(missing)
			end

			if ismissing(roiName)
				roiName = sprintf("%s_cluster%d.dscalar.nii", this.clusterization.dataset.contrast.name, this.id);
			end
			
			save@ni.dataset.cluster.Cluster(this, roiName);
		end
	end
	
	methods (Access = protected)
		function p = getStats (this)
			p = computeClusterStats(this(1).clusterization.dataset, this);
		end
	end
end
