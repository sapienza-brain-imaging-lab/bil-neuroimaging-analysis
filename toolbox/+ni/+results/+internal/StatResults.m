classdef StatResults < handle
	properties (GetAccess = public, SetAccess = private, Dependent)
		zScore
		uncorrectedP
		fweP
		fdrP
		topoFdrP
	end
	
	properties (GetAccess = protected, SetAccess = private)
		p
	end
	
	methods
		function zScore = get.zScore (this)
			if isempty(this.p)
				computeStatResults(this);
			end
			zScore = this.p(1);
		end
		
		function uncorrectedP = get.uncorrectedP (this)
			if isempty(this.p)
				computeStatResults(this);
			end
			uncorrectedP = this.p(2);
		end
		
		function fweP = get.fweP (this)
			if isempty(this.p)
				computeStatResults(this);
			end
			fweP = this.p(3);
		end
		
		function fdrP = get.fdrP (this)
			if isempty(this.p)
				computeStatResults(this);
			end
			fdrP = this.p(4);
		end
		
		function topoFdrP = get.topoFdrP (this)
			if isempty(this.p)
				computeStatResults(this);
			end
			topoFdrP = this.p(5);
		end
	end
	
	methods (Access = public)
		function computeStats (this)
			j = cellfun(@isempty, {this.p});
			if any(j)
				computeStatResults(this(j));
			end
		end

		function T = table (this)
			if isempty(this)
				pval = zeros(0,5);
			else
				computeStats(this);
				pval = cat(1, this.p);
			end
			T = array2table(cat(1, pval), 'VariableNames', ...
				["Z", "UncorrectedP", "FweP", "FdrP", "TopoFdrP"]);
		end
	end
	
	methods (Access = private)
		function computeStatResults (this)
			if isscalar(this)
				this.p = getStats(this);
			elseif ~isempty(this)
				val = num2cell(getStats(this), 2);
				[this.p] = val{:};
			end
		end
	end
	
	methods (Access = protected, Abstract)
		p = getStats(this)
	end
end
