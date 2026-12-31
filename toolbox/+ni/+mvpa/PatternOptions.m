classdef PatternOptions < mixin.serializable
	properties
		searchlightRadius(1,1)		double {mustBeInteger, mustBeNonnegative} = 0
		searchlightMinExtent(1,1)	double {mustBeInteger, mustBeNonnegative} = 0
		regions(1,:)				ni.region.Region = ni.region.Region.empty
		extractionOptions(1,1)		ni.region.ExtractionOptions = ni.region.ExtractionOptions
	end
end