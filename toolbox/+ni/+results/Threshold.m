classdef (HandleCompatible) Threshold < mixin.serializable & mixin.comparable
	properties (Access = public, SetObservable, AbortSet)
		heightThreshold(1,1)		double {mustBeReal, mustBePositive, mustBeLessThanOrEqual(heightThreshold,1)} = 0.001	% Height threshold (critical p)
		heightThresholdType(1,1)	ni.results.ThresholdType = ni.results.ThresholdType.Uncorrected		% Type of height threshold: Uncorrected, FWE, FDR
		extentThreshold(1,1)		double {mustBeReal, mustBePositive, mustBeLessThanOrEqual(extentThreshold,1)} = 0.05	% Extent threshold (critical p)
		extentThresholdType(1,1)	ni.results.ThresholdType = ni.results.ThresholdType.FDR		% Type of extent threshold: Uncorrected, FWE, FDR
		minClusterExtent(1,1)		double {mustBeInteger, mustBeNonnegative} = 0
		minPeakDistance(1,1)		double {mustBeReal, mustBeFinite, mustBeNonnegative} = 0
		minBasinSize(1,1)			double {mustBeReal, mustBeFinite, mustBeNonnegative} = 0
		minBasinDepth(1,1)			double {mustBeReal, mustBeFinite, mustBeNonnegative} = 0
		minBasinVolume(1,1)			double {mustBeReal, mustBeFinite, mustBeNonnegative} = 0
	end
	
	methods
		function this = Threshold (heightThreshold, heightThresholdType, extentThreshold, extentThresholdType, arg)
			arguments
				heightThreshold(1,1)			= 0.001
				heightThresholdType(1,1)		ni.results.ThresholdType = ni.results.ThresholdType.Uncorrected							% Type of height threshold: Uncorrected, FWE, FDR
				extentThreshold(1,1)			double {mustBeReal, mustBePositive, mustBeLessThanOrEqual(extentThreshold,1)} = 0.05	% Extent threshold (critical p)
				extentThresholdType(1,1)		ni.results.ThresholdType = ni.results.ThresholdType.FDR		% Type of extent threshold: Uncorrected, FWE, FDR
				arg.minClusterExtent(1,1)		double {mustBeInteger, mustBeNonnegative} = 0
				arg.minPeakDistance(1,1)		double {mustBeReal, mustBeFinite, mustBeNonnegative} = 0
				arg.minBasinSize(1,1)			double {mustBeReal, mustBeFinite, mustBeNonnegative} = 0
				arg.minBasinDepth(1,1)			double {mustBeReal, mustBeFinite, mustBeNonnegative} = 0
				arg.minBasinVolume(1,1)			double {mustBeReal, mustBeFinite, mustBeNonnegative} = 0
			end
			
			if isobject(heightThreshold)
				this = copyThreshold(heightThreshold, this);
				return;
			end

			this.heightThreshold		= heightThreshold;
			this.heightThresholdType	= heightThresholdType;
			this.extentThreshold		= extentThreshold;
			this.extentThresholdType	= extentThresholdType;
			this.minClusterExtent		= arg.minClusterExtent;
			this.minPeakDistance		= arg.minPeakDistance;
			this.minBasinSize			= arg.minBasinSize;
			this.minBasinDepth			= arg.minBasinDepth;
			this.minBasinVolume			= arg.minBasinVolume;
		end

		function that = copyThreshold (this, that)
			arguments
				this(1,1)	ni.results.Threshold
				that(1,1)	ni.results.Threshold
			end

			that.heightThreshold		= this.heightThreshold;
			that.heightThresholdType	= this.heightThresholdType;
			that.extentThreshold		= this.extentThreshold;
			that.extentThresholdType	= this.extentThresholdType;
			that.minClusterExtent		= this.minClusterExtent;
			that.minPeakDistance		= this.minPeakDistance;
			that.minBasinSize			= this.minBasinSize;
			that.minBasinDepth			= this.minBasinDepth;
			that.minBasinVolume			= this.minBasinVolume;			
		end
	end
end
