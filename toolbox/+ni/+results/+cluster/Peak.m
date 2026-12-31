classdef Peak < ni.dataset.cluster.Peak & ni.results.internal.StatResults
	methods (Access = public)
		function T = table (this)
			T = table@ni.dataset.cluster.Peak(this);
			if ~isempty(T)
				T.Properties.VariableNames{strcmp(T.Properties.VariableNames, 'Value')} = char(this(1).clusterization.dataset.contrast.type);
			end
			T2 = table@ni.results.internal.StatResults(this);
			T = [T, T2];
		end
	end
	
	methods (Access = protected)
		function p = getStats (this)
			p = computePeakStats(this(1).clusterization.dataset, this);
		end
	end
end
