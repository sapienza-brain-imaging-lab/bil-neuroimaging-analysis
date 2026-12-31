classdef StatisticalMap < ni.region.Region
	properties (Access = public)
		contrast		ni.reference.results.Contrast {mustBeScalarOrEmpty} = ni.reference.results.Contrast.empty
	end
	
	methods
		function this = StatisticalMap (contrast)
			this.contrast = contrast;
		end

		function this = set.contrast (this, contrast)
			this.contrast = contrast;
			this = setContrast(this);
		end
	end
	
	methods (Access = protected)
		function this = setContrast (this)
		end

		function [weight, value] = applyRegion (this, space)
			map = getContrast(this.contrast);
			map = map.stats;
			[weight, value] = regionWeights(map, space);
		end

		function space = defaultSpace (this)
			map = getContrast(this.contrast);
			space = map.stats.space;			
		end
	end
end