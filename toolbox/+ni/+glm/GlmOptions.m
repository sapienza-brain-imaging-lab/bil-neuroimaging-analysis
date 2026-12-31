classdef GlmOptions < mixin.serializable & mixin.comparable
	properties (Access = public)
		smoothing(1,1)				double {mustBeInteger, mustBeNonnegative} = 4
	end

	properties (Access = public, Dependent)
		precomputedDistances
	end

	properties (Access = public)
		serialCorrelation(1,1)		string {mustBeMember(serialCorrelation, ["none","AR(1)","FAST"])} = "AR(1)"
		ufp(1,1)					double {mustBePositive, mustBeLessThanOrEqual(ufp,1)} = 0.001
		globalScaling(1,1)			logical = false
		volumeGlobalThreshold(1,1)	double {mustBeNonnegative} = 0.8
		maxResiduals(1,1)			double {mustBeInteger, mustBeNonnegative} = 64
		maskZeros(1,1)				logical = true
	end

	properties (GetAccess = ?io.serializer, SetAccess = ?io.serializer)
		precomputedDistanceFiles(1,:)		string = string.empty
	end

	properties (Access = private)
		distanceFiles(1,:)			string
	end

	properties (Access = private, Transient)
		distances(1,:)				ni.space.surface.GeodesicDistances
	end

	methods
		function this = GlmOptions (options, arg)
			arguments
				options		ni.glm.GlmOptions {mustBeScalarOrEmpty} = ni.glm.GlmOptions.empty
				arg.?ni.glm.GlmOptions
			end

			if ~isempty(options)
				this = options;
			end
			fn = fieldnames(arg);
			for i=1:length(fn)
				this.(fn{i}) = arg.(fn{i});
			end
		end

		function d = get.precomputedDistances (this)
			if ~isempty(this.distances)
				d = this.distances;
			elseif ~isempty(this.distanceFiles)
				d = ni.space.surface.GeodesicDistances.load(this.distanceFiles);
			else
				d = ni.space.surface.GeodesicDistances.empty;
			end
		end

		function this = set.precomputedDistances (this, d)
			if (ischar(d) || iscellstr(d) || isstring(d)) && all(isfile(d))
				this.precomputedDistanceFiles = d;
				this.distanceFiles = io.abspath(io.dirtags.apply(d));
				this.distances = ni.space.surface.GeodesicDistances.load(this.distanceFiles);
			else
				this.distances = d;
				if isempty(d)
					this.distanceFiles(:) = [];
					this.precomputedDistanceFiles(:) = [];
				elseif isempty(this.precomputedDistanceFiles)
					this.distanceFiles = "distances.mat";
					this.precomputedDistanceFiles = "distances.mat";
				end
			end
		end
	end

	properties (Access = private, Constant)
		customizeEncoding = @customizeEncoding
	end
end

function customizeEncoding (classInfo)
	classInfo.Property("precomputedDistances").Enabled = false;
	classInfo.BeforeEncoding = @beforeEncoding;
	classInfo.AfterDecoding = @afterDecoding;
end

function this = beforeEncoding (this, encoder)
	if isequal(this.distanceFiles, "distances.mat")
		% Given as an object: they are saved near the options
		if strlength(encoder.Options.FileName) > 0
			save(this.precomputedDistances, fullfile(encoder.Options.ReferenceFolder, this.distanceFiles));
		end
	elseif ~isempty(this.precomputedDistanceFiles)
		% Refer to the original file, without copying it
		fileName = io.abspath(io.dirtags.apply(this.precomputedDistanceFiles), encoder.Options.ReferenceFolder);
		if ~isequal(this.distanceFiles, fileName)
			this.precomputedDistanceFiles = io.relpath(this.distanceFiles, encoder.Options.ReferenceFolder);
		end
	end
end

function this = afterDecoding (this, decoder)
	if isempty(this.precomputedDistanceFiles)
		this.distanceFiles = string.empty;
	else
		this.distanceFiles = io.abspath(io.dirtags.apply(this.precomputedDistanceFiles), decoder.Options.ReferenceFolder);
	end
end