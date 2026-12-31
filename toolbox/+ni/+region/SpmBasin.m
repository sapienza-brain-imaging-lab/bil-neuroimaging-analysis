classdef SpmBasin < ni.region.StatisticalMap & ni.region.internal.Clusterization
	methods
		function this = SpmBasin (contrast, location)
			this = this@ni.region.StatisticalMap(contrast);
			this = this@ni.region.internal.Clusterization("basin");
			this.location = location;
			if isempty(this.element)
				this(:) = [];
			end
		end
	end
	
	methods (Access = protected)
		function [weight, value] = applyRegion (this, space)
			[weight, value] = applyRegion@ni.region.internal.Clusterization(this, space);
		end

		function dataset = getDataset (this)
			map = getContrast(this.contrast);
			dataset = map.stats;
		end

		function space = defaultSpace (this)
			space = defaultSpace@ni.region.internal.Clusterization(this);
		end

		function this = setContrast (this)
			this = computeElement(this);
		end
	end
end