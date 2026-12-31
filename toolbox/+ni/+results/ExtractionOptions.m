classdef ExtractionOptions < ni.region.ExtractionOptions
	properties (Access = public)
		percentSignalChange(1,1)		logical = false
		noiseNormalization(1,1)			string {mustBeMember(noiseNormalization,["none","univariate","multivariate"])} = "none"
		adjustMode(1,1)					string {mustBeMember(adjustMode, ["none","beforeSummary","afterSummary"])} = "beforeSummary"
		adjustContrast					ni.glm.contrast.Contrast {mustBeScalarOrEmpty} = ni.glm.contrast.Contrast.empty
	end
	
	methods
		function this = ExtractionOptions (arg)
			arguments
				arg.?ni.results.ExtractionOptions
			end

			fn = fieldnames(arg);
			for i=1:length(fn)
				this.(fn{i}) = arg.(fn{i});
			end
		end

		function this = set.adjustContrast (this, contrast)
			if ~isempty(contrast)
				assert(contrast.type == ni.glm.contrast.ContrastType.F, 'Adjust contrast must be an F contrast.');
			end
			this.adjustContrast = contrast;
		end
	end
end