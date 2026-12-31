classdef ContrastResults < ni.results.internal.StatResults
	properties (GetAccess = public, SetAccess = private)
		contrast
		amplitude
		value
	end
	
	methods (Access = ?ni.results.Results)
		function this = ContrastResults (results, beta, resMS, residual)
			if nargin
				C = results.contrast;
				[A, S] = evaluate(C, beta, resMS);
				if ~isempty(results.regionalContrastFcn)
					[A, S] = results.regionalContrastFcn(results, results.designMatrix.X * beta + residual, A, S);
				end
				[m, n] = size(A);
				
				C = repmat(num2cell(C)', 1, n);
				A = num2cell(A);
				S = num2cell(S);
				
				this(m,n) = ni.results.contrast.ContrastResults;
				[this.contrast] = C{:};
				[this.amplitude]  = A{:};
				[this.value] = S{:};
			end
		end
	end
	
	methods (Access = public)
		function T = table (this)
			Contrast = [this.contrast];
			Type = [Contrast.type]';
			df = arrayfun(@(x)x.df, Contrast, UniformOutput=false);
			df = cat(1, df{:});
			EffectDf = df(:,1);
			ErrorDf  = df(:,2);
			Contrast = [Contrast.name]';
			Effect = [this.amplitude]';
			Stat = [this.value]';
			T = table(Contrast, Type, Effect, EffectDf, ErrorDf, Stat);
			T2 = table@ni.results.internal.StatResults(this);
			T2.FweP = [];
			T2.FdrP = [];
			T2.TopoFdrP = [];
			T = [T, T2];
		end
		
		function disp (this)
			if numel(this) > 1
				disp(table(this));
			else
				disp@handle(this);
			end
		end
	end
	
	methods (Access = protected)
		function p = getStats (this)
			p = NaN(length(this), 5);
			for i=1:length(this)
				p(i,:) = computeContrastStats(this(i).contrast.stats, this(i).value);
			end
		end
	end
end
