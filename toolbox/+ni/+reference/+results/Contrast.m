classdef Contrast < ni.reference.results.Results & ni.results.Threshold
	properties (GetAccess = public, SetAccess = {?ni.reference.results.Contrast, ?io.serializer})
		contrastName(1,1)	string
	end

	properties (Access = private, Transient)
		prContrast			ni.results.contrast.BaseContrast = ni.results.contrast.Contrast.empty
	end

	methods
		function this = Contrast (directory, fileName, contrast)
			if nargin > 2
				directory	= mustBeNonZeroLengthString(directory);
				fileName	= mustBeNonZeroLengthString(fileName);
				contrast	= mustBeNonZeroLengthStrings(contrast);
				directory	= fullfile(directory, fileName);
			elseif nargin > 1
				contrast	= mustBeNonZeroLengthStrings(fileName);
			else				
				contrast	= mustBeContrast(directory);
				directory	= contrast.results;
			end

			this = this@ni.reference.results.Results(directory);
			if isstring(contrast)
				this.contrastName = contrast(1);
				for i=2:length(contrast)
					this(i) = copy(this(1));
					this(i).contrastName = contrast(i);
				end
			else
				this.prContrast = contrast(1);
				for i=2:length(contrast)
					this(i) = copy(this(1));
					this(i).prContrast = contrast(i);
				end
				[this.contrastName] = contrast.name;
				stats = [contrast.stats];
				thresh = [stats.threshold];
				[this.heightThreshold] = thresh.heightThreshold;
				[this.heightThresholdType] = thresh.heightThresholdType;
				[this.extentThreshold] = thresh.extentThreshold;
				[this.extentThresholdType] = thresh.extentThresholdType;
				[this.minClusterExtent] = thresh.minClusterExtent;
				[this.minPeakDistance] = thresh.minPeakDistance;
				[this.minBasinSize] = thresh.minBasinSize;
				[this.minBasinDepth] = thresh.minBasinDepth;
				[this.minBasinVolume] = thresh.minBasinVolume;

				t = this(i);
				addlistener(t, {'heightThreshold', 'heightThresholdType', ...
					'extentThreshold', 'extentThresholdType', 'minClusterExtent', ...
					'minPeakDistance', 'minBasinSize', 'minBasinDepth', 'minBasinVolume'}, ...
					'PostSet', @t.thresholdChanged);
			end
		end

		function C = getContrast (this)
			for i=1:numel(this)
				if isempty(this(i).prContrast)
					this(i).prContrast = findContrast(getResults(this(i)), this(i).contrastName);
					this(i).prContrast.stats.threshold = ni.results.Threshold(this(i));
				end
			end
			C = [this.prContrast];
		end
	end

	methods (Access = protected)
		function onFlush (this)
			onFlush@ni.reference.results.Results(this);
			this.prContrast(:) = [];
		end

		function e = compareObjects (this, that)
			e = string([this.directory]) == string([that.directory]) ...
				& string([this.fileName]) == string([that.fileName]) ...
				& string([this.contrastName]) == string([that.contrastName]);
		end
	end

	methods (Access = private)
		function thresholdChanged (this, prop, ~)
			if ~isempty(this.prContrast)
				this.prContrast.stats.threshold.(prop.Name) = this.(prop.Name);
			end
		end
	end

	properties (Access = private, Constant)
		customizeEncoding = @customizeEncoding
	end
end

function customizeEncoding (classInfo)
	classInfo.AfterDecoding = @afterDecoding;
end

function this = afterDecoding (this, ~)
	this.prContrast(:) = [];
end

function str = mustBeNonZeroLengthString (str)
	arguments
		str(1,1)	string {mustBeNonzeroLengthText}
	end
end

function str = mustBeNonZeroLengthStrings (str)
	arguments
		str(1,:)	string {mustBeNonzeroLengthText}
	end
end

function contrast = mustBeContrast (contrast)
	arguments
		contrast(1,:)	ni.results.contrast.BaseContrast
	end
end
