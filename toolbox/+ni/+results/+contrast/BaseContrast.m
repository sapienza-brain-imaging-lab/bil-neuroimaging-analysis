classdef (Abstract) BaseContrast < handle
	properties (GetAccess = public, SetAccess = immutable)
		results		ni.results.Results
	end
	
	properties (GetAccess = public, SetAccess = private, Dependent)
		stats(1,1)	ni.results.StatisticalMap
	end
	
	properties (GetAccess = public, SetAccess = {?ni.results.contrast.BaseContrast, ?io.serializer})
		df(1,:)		double {mustBeFinite, mustBePositive}
		covariance	double		% Covariance of repeated measures, for saved contrasts
	end

	properties (GetAccess = protected, SetAccess = private)
		prStatMap	ni.results.StatisticalMap
		cinfo		ni.results.internal.ContrastInfo
	end

	methods (Access = protected)
		function this = BaseContrast (results)
			arguments
				results(1,1)	ni.results.Results
			end

			this.results = results;
		end
	end

	methods
		function delete (this)
			delete(this.prStatMap);
		end
		
		function stats = get.stats (this)
			if isvalid(this.results) && (isempty(this.prStatMap) || ~isvalid(this.prStatMap))
				this.prStatMap = ni.results.StatisticalMap(this, this.results, this.cinfo);
			end
			stats = this.prStatMap;
		end

		function fileName = save (this, fileName, arg)
			arguments
				this(1,:)				ni.results.contrast.BaseContrast
				fileName(1,:)			string = string(missing)
				arg.thresholded(1,1)	logical = true
			end

			fileName = getFileName(this, fileName, "stats");
			save(this.stats, fileName, thresholded=arg.thresholded);
		end

		function J = json (this, arg)
			arguments
				this(1,:)		ni.results.contrast.BaseContrast
				arg.task(1,1)	string = string(missing)
			end
			
			J = struct(...
				'ContrastName',		{this.name}, ...
				'Distribution',		cellstr([this.type]), ...
				'DegreesOfFreedom',	{this.df}, ...
				'NumberOfContrasts',1, ...
				'ReselCounts',		struct('Volume', [], 'Surface', []), ...
				'Smoothness',		struct('Volume', [], 'Surface', []), ...
				'VoxelsToResels',	struct('Volume', [], 'Surface', []) ...
				);
			for i=1:length(J)
				if strlength(arg.task) > 0
					J(i).TaskName = arg.task;
				end
				if isa(this(i), 'ni.results.contrast.Conjunction') && this(i).conjunctionType == ni.glm.contrast.ConjunctionType.Or
					J(i).NumberOfContrasts = length(this(i).contrast);
				end
				J(i).ReselCounts.Volume = this(i).results.smoothness.Rvol;
				J(i).ReselCounts.Surface = this(i).results.smoothness.Rsrf;
				J(i).Smoothness.Volume = this(i).results.smoothness.FWHMvol;
				J(i).Smoothness.Surface = this(i).results.smoothness.FWHMsrf;
				J(i).VoxelsToResels.Volume = this(i).results.smoothness.V2Rvol;
				J(i).VoxelsToResels.Surface = this(i).results.smoothness.V2Rsrf;
				glm = this(i).results.glm;
				if isa(glm, 'ni.glm.basic.Anova') && glm.repeatedMeasures
					% All subjects have the same covariance
					xVi = this(i).results.xVi;
					first = xVi.I(:,1) == 1;
					J(i).Covariance = full(xVi.V(first,first));
				end
			end
		end
	end

	methods (Access = public, Sealed)
		function ref = getReference (this)
			ref = ni.reference.results.Contrast.empty;
			for i=1:numel(this)
				ref(i) = ni.reference.results.Contrast(this(i));
			end
			ref = reshape(ref, size(this));
		end
	end

	methods (Access = protected, Sealed)
		function getContrastInfo (this)
			this.cinfo = ni.results.internal.ContrastInfo.load(this, @this.getAmplitudeData, @this.getStatsData);
			this.df = this.cinfo.df;
			this.covariance = this.cinfo.covariance;
		end

		function saveSidecar (this, fileName, arg)
			arguments
				this(1,:)		ni.results.contrast.BaseContrast
				fileName(1,:)	string
				arg.task(1,1)	string = string(missing)
			end

			J = json(this, task=arg.task);
			for i=1:numel(this)
				[p,f] = fileparts(fileName(i));
				f = regexp(f, '^([^.]+)', 'tokens', 'once');
				io.jsonencode(J(i), fullfile(p, f + ".json"));
			end
		end

		function fileName = getFileName(this, fileName, suffix)
			if isscalar(fileName) && ismissing(fileName)
				fileName = repmat(fileName, size(this));
			end
			assert(length(this) == length(fileName), 'Matrix dimensions must agree.');
			for i=1:length(fileName)
				if ismissing(fileName(i))
					hasDirectory = strlength(this(i).results.directory) > 0;
					hasFilename = strlength(this(i).results.fileName) > 0;
					if ~hasDirectory && ~hasFilename
						fileName(i) = "";
					elseif ~hasDirectory
						fileName(i) = this(i).results.fileName + "_";
					elseif ~hasFilename
						fileName(i) = this(i).results.directory + filesep;
					else
						fileName(i) = this(i).results.directory + filesep + this(i).results.fileName + "_";
					end
					fileName(i) = fileName(i) + this(i).name + "_" + suffix;
				end
				if ~endsWith(fileName(i), '.nii') && ~endsWith(fileName(i), '.nii.gz') && ~endsWith(fileName(i), '.gii')
					fileName(i) = fileName(i) + ".dscalar.nii";
				end
			end
		end
	end

	methods (Access = protected, Abstract)
		amplitude = getAmplitudeData (this)
		stats = getStatsData (this)
	end
end
