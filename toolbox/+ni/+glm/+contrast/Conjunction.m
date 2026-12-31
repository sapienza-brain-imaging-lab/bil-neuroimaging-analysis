classdef (HandleCompatible) Conjunction < ni.glm.contrast.BaseContrast
	properties (GetAccess = public, SetAccess = {?ni.glm.contrast.Conjunction, ?io.serializer})
		contrast(1,:)		ni.glm.contrast.Contrast
	end
	
	properties (GetAccess = public, SetAccess = ?io.serializer)
		conjunctionType
	end
	
	methods (Access = ?ni.glm.contrast.BaseContrast)
		function this = Conjunction (contrast, conjunctionType, arg)
			arguments
				contrast(1,:)			ni.glm.contrast.Contrast
				conjunctionType(1,1)	ni.glm.contrast.ConjunctionType = ni.glm.contrast.ConjunctionType.And	% Type of conjunction null: Global (Or) or Conjunction (And)
				arg.name(1,1)			string = string(missing)
			end

			if ismissing(arg.name) || strlength(arg.name) == 0
				switch conjunctionType
					case ni.glm.contrast.ConjunctionType.And
						arg.name = join([contrast.name], " AND ");
					case ni.glm.contrast.ConjunctionType.Or
						arg.name = join([contrast.name], " OR ");
				end
			end
			
			this = this@ni.glm.contrast.BaseContrast(arg.name, contrast(1).type);
			this.contrast = contrast;
			this.conjunctionType = conjunctionType;
		end
	end
	
	methods (Access = protected)
		function p = getComparableProperties (~)
			p = {'name','type','contrast'};
		end

		function checkPredictors (this, predictor)
			check(this.contrast, predictor);
		end
		
		function that = applyToDesignMatrix (this, dm)
			that = expand(this, dm);
			for i=1:length(that)
				that(i).contrast = apply(that(i).contrast, dm);
			end
		end

		function that = applyToResults (this, results)
			that = expand(this, results.designMatrix);
			that = arrayfun(@(c)ni.results.contrast.Conjunction(c.contrast, c.conjunctionType, results, name=c.name), that, 'UniformOutput', false);
			that = [that{:}];
		end

		function that = expand (this, dm)
			% As for contrasts: one conjunction of the F contrasts, and one for
			% the T contrasts of each column
			that = ni.glm.contrast.Conjunction.empty;
			[C, suffix] = arrayfun(@(c)expand(c, dm), this.contrast, 'UniformOutput', false);
			if any(cellfun(@isempty, C))
				return;
			end
			if ~isscalar(suffix) && ~isequal(suffix{:})
				error('ni:glm:contrast', 'The contrasts of conjunction "%s" have different columns.', this.name);
			end
			for i=1:length(suffix{1})
				c = cellfun(@(x)x(i), C);
				that(i) = conjunction(c, this.conjunctionType, name=this.name + suffix{1}(i));
			end
		end
	end
end