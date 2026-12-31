classdef ContrastInfo
	properties (GetAccess = public, SetAccess = private)
		df(1,:)			double {mustBeFinite, mustBePositive}
		n(1,1)			double {mustBeInteger, mustBePositive} = 1
		Rvol(1,:)		double
		FWHMvol(1,:)	double
		V2Rvol(1,:)		double
		Rsrf(1,:)		double
		FWHMsrf(1,:)	double
		V2Rsrf(1,:)		double
		covariance		double
		getAmplitude	function_handle
		getStats		function_handle
	end

	methods (Access = ?ni.results.contrast.BaseContrast, Static)
		function this = load (contrast, getAmplitude, getStats)
			arguments
				contrast(1,1)		ni.results.contrast.BaseContrast
				getAmplitude(1,1)	function_handle
				getStats(1,1)		function_handle
			end

			this = ni.results.internal.ContrastInfo;
			[fileName, found] = getSavedContrastImage(contrast);
			if found
				try
					S = io.jsondecode(fileName(4));
					this.df = S.DegreesOfFreedom;
					this.n = S.NumberOfContrasts;
					this.Rvol = S.ReselCounts.Volume;
					this.FWHMvol = S.Smoothness.Volume;
					this.V2Rvol = S.VoxelsToResels.Volume;
					this.Rsrf = S.ReselCounts.Surface;
					this.FWHMsrf = S.Smoothness.Surface;
					this.V2Rsrf = S.VoxelsToResels.Surface;
					if isfield(S, 'Covariance')
						this.covariance = S.Covariance;
					end
					this.getAmplitude = @()readMap(fileName(1));
					this.getStats = @()readMapData(fileName(2));
				catch
					found = false;
				end
			end
			if ~found
				S = contrast.results.smoothness;
				this.df = contrast.df;
				if isa(contrast, 'ni.results.contrast.Conjunction') && contrast.conjunctionType == ni.glm.contrast.ConjunctionType.Or
					this.n = length(contrast.contrast);
				else
					this.n = 1;
				end
				this.Rvol = S.Rvol;
				this.FWHMvol = S.FWHMvol;
				this.V2Rvol = S.V2Rvol;
				this.Rsrf = S.Rsrf;
				this.FWHMsrf = S.FWHMsrf;
				this.V2Rsrf = S.V2Rsrf;
				this.getAmplitude = getAmplitude;
				this.getStats = getStats;
			end
		end
	end

	methods (Access = private)
		function this = ContrastInfo
		end
	end
end

function [fileName, found] = getSavedContrastImage (contrast)
	if ismissing(contrast.results.directory) || ismissing(contrast.results.fileName)
		fileName = string.empty;
		found = false;
		return;
	end
	[fileName, found] = getFileName(contrast, "contrast");
	if ~found && isa(contrast, 'ni.results.contrast.Contrast') ...
			&& isscalar(contrast.predictor) ...
			&& isequal(contrast.name, contrast.predictor) ...
			&& isequal(contrast.weight, 1)
		[fileName, found] = getFileName(contrast, "condition");
		if ~found
			[fileName, found] = getFileName(contrast, "parameter");
		end
		if ~found
			[fileName, found] = getFileName(contrast, "regressor");
		end
		if ~found
			[fileName, found] = getFileName(contrast, "seed");
		end
		if ~found
			[fileName, found] = getFileName(contrast, "interaction");
		end
	end
end

function [fileName, found] = getFileName (contrast, type)
	fileName = fullfile(contrast.results.directory, ...
		contrast.results.fileName ...
		+ "_" + type + "-" + contrast.name ...
		+ "_stat-" + ["effect"; statName(contrast)] ...
		+ ["_boldmap.dscalar.nii", "_boldmap.json"]);
	if isConjunction(contrast)
		found = all(isfile(fileName([2,4])));
	else
		found = all(isfile(fileName(:)));
	end
end

function name = statName (contrast)
	if contrast.type == ni.glm.contrast.ContrastType.F
		name = "F";
	else
		name = "t";
	end
end

function dataset = readMap (fileName)
	dataset = ni.load.dataset(fileName);
end

function data = readMapData (fileName)
	dataset = ni.load.dataset(fileName);
	data = value(dataset.data);
end