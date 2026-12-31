classdef StatisticalMap < ni.dataset.Dataset
	properties (GetAccess = public, SetAccess = immutable)
		results
		contrast
	end

	properties (GetAccess = public, SetAccess = private, Dependent)
		name
		df
	end

	properties (Access = public, Dependent, AbortSet)
		threshold(1,1)		ni.results.Threshold
		explicitMask(1,:)	logical
	end

	properties (GetAccess = public, SetAccess = private, Dependent)
		cluster
		clusterMap
		clusterSize

		peak
		peakMap
		peakIndex

		basin
		basinMap
		basinSize
		basinDepth
		basinVolume
	end

	properties (Access = private)
		prThreshold			= ni.results.Threshold(0.001, 'Unc', 0.05, 'FDR')
		prMask
		prDataset
	end

	properties (Access = private, Transient)
		contrastInfo
		volumeMask
		prClusterization	ni.results.cluster.Clusterization
		mustUpdateMask		= true
		mustUpdateHeight	= true
		mustUpdateExtent	= true
		updating			= false
		prHeightMask		= []

		n
		Rvol
		Rsrf
		Svol
		Ssrf
		STAT
		uVol
		uSrf
		PsVol
		PsSrf
		PpVol
		PpSrf
		PcVol
		PcSrf
	end

	properties (GetAccess = ?io.serializer, SetAccess = ?io.serializer)
		resultsFile(1,1)	string
	end

	events (ListenAccess = public, NotifyAccess = private)
		ThresholdChanged
	end

	methods (Access = ?ni.results.contrast.BaseContrast)
		function this = StatisticalMap (contrast, results, contrastInfo)
			arguments
				contrast(1,1)		ni.results.contrast.BaseContrast
				results(1,1)		ni.results.Results
				contrastInfo(1,1)	ni.results.internal.ContrastInfo
			end

			this = this@ni.dataset.Dataset( ...
				ni.types.dimensions.Maps(string(contrast.type)), ...
				results.space, ...
				data.cache(@(~)contrastInfo.getStats(), [1, results.space.dim]));
			this.results = results;
			this.contrast = contrast;
			this.contrastInfo = contrastInfo;
			this.renderOptions.colorMap = "hot";

			this.prDataset = ni.dataset.Dataset(this.rows, this.space, this.data);
			addlistener(this.prDataset, 'DataChanged', @this.maskChanged);
			addlistener(this.contrast, 'ObjectBeingDestroyed', @(~,~)delete(this));
			this.data = ni.results.internal.ThresholdedData(this.data, this, true);

			warning('off','SPM:outOfRangeNormal');
			warning('off','SPM:outOfRangePoisson');
		end
	end

	methods
		function name = get.name (this)
			name = this.contrast.name;
		end

		function df = get.df (this)
			df = this.contrast.df;
		end

		function threshold = get.threshold (this)
			threshold = this.prThreshold;
		end

		function set.threshold (this, newThreshold)
			oldThreshold = this.prThreshold;
			this.prThreshold = newThreshold;
			dataChanged = false;

			if newThreshold.heightThresholdType ~= oldThreshold.heightThresholdType ...
					|| newThreshold.heightThreshold ~= oldThreshold.heightThreshold
				this.mustUpdateHeight = true;
				dataChanged = true;
			end

			if newThreshold.extentThresholdType ~= oldThreshold.extentThresholdType ...
					|| newThreshold.extentThreshold ~= oldThreshold.extentThreshold ...
					|| newThreshold.minClusterExtent ~= oldThreshold.minClusterExtent
				this.mustUpdateExtent = true;
				dataChanged = true;
			end

			if ~isempty(this.prClusterization)
				this.prClusterization.options.minPeakDistance = newThreshold.minPeakDistance;
				this.prClusterization.options.minBasinSize = newThreshold.minBasinSize;
				this.prClusterization.options.minBasinDepth = newThreshold.minBasinDepth;
				this.prClusterization.options.minBasinVolume = newThreshold.minBasinVolume;
			end

			notify(this, 'ThresholdChanged');
			if dataChanged
				notify(this, 'DataChanged');
			end
		end

		function mask = get.explicitMask (this)
			mask = this.prDataset.mask;
		end

		function set.explicitMask (this, mask)
			this.prDataset.mask = mask;
		end

		function val = get.cluster (this)
			updateStatisticalMap(this);
			val = this.prClusterization.cluster;
		end

		function val = get.clusterMap (this)
			updateStatisticalMap(this);
			val = this.prClusterization.clusterMap;
		end

		function val = get.clusterSize (this)
			updateStatisticalMap(this);
			val = this.prClusterization.clusterSize;
		end

		function val = get.peak (this)
			updateStatisticalMap(this);
			val = this.prClusterization.peak;
		end

		function val = get.peakMap (this)
			updateStatisticalMap(this);
			val = this.prClusterization.peakMap;
		end

		function val = get.peakIndex (this)
			updateStatisticalMap(this);
			val = this.prClusterization.peakIndex;
		end

		function val = get.basin (this)
			updateStatisticalMap(this);
			val = this.prClusterization.basin;
		end

		function val = get.basinMap (this)
			updateStatisticalMap(this);
			val = this.prClusterization.basinMap;
		end

		function val = get.basinSize (this)
			updateStatisticalMap(this);
			val = this.prClusterization.basinSize;
		end

		function val = get.basinDepth (this)
			updateStatisticalMap(this);
			val = this.prClusterization.basinDepth;
		end

		function val = get.basinVolume (this)
			updateStatisticalMap(this);
			val = this.prClusterization.basinVolume;
		end
	end

	methods (Access = public)
		function ref = reference (this)
			ref = reference([this.contrast]);
		end

		function D = dataset (this)
			D = ni.dataset.Dataset.empty;
			for i=1:numel(this)
				D(i) = ni.dataset.Dataset(this.rows, this.space, copy(this.data));
			end
		end

		function that = copy (this, arg)
			arguments
				this				ni.results.StatisticalMap
				arg.CopyData(1,1)	logical = false %#ok<INUSA>
				arg.Rows(1,:)		{mustBeNumericOrLogical} = []
			end

			that = this;
			for i=1:numel(this)
				that(i) = ni.results.StatisticalMap(this(i).contrast, this(i).results, this(i).contrastInfo);
				that(i).threshold = this(i).prThreshold;
			end
		end

		function [varargout] = applyThreshold (this, varargin)
			if nargin > 1 && isnumeric(varargin{1})
				varargout{1} = applyThreshold@ni.dataset.Dataset(this, varargin{:});
			else
				thresh = ni.results.Threshold(varargin{:});
				if nargout > 0
					this = copy(this);
					varargout = {this};
				else
					varargout = {};
				end
				for i=1:numel(this)
					this(i).threshold = thresh;
				end
			end
		end

		function [clu, varargout] = clusterize (this, arg)
			arguments
				this(1,1)			ni.dataset.Dataset
				arg.Row(1,1)		double {mustBeInteger, mustBePositive} = 1 %#ok<INUSA>
			end

			updateStatisticalMap(this);
			clu = this.prClusterization.clusterMap;
			if nargout > 1
				varargout{1} = this.prClusterization.peakIndex;
			end
		end

		function peak = peaks (this, arg)
			arguments
				this(1,1)			ni.dataset.Dataset
				arg.Row(1,1)		double {mustBeInteger, mustBePositive} = 1 %#ok<INUSA>
			end

			updateStatisticalMap(this);
			peak = this.prClusterization.peakIndex;
		end

		function [clu, peak] = watershed (this, peak, arg)
			arguments
				this(1,1)			ni.dataset.Dataset
				peak				double {mustBeInteger, mustBePositive} = [] %#ok<INUSA>
				arg.Row(1,1)		double {mustBeInteger, mustBePositive} = 1 %#ok<INUSA>
			end

			updateStatisticalMap(this);
			clu = this.prClusterization.basinMap;
			peak = this.prClusterization.peakIndex;
		end

		function C = clusterization (this, varargin) %#ok<VANUS>
			updateStatisticalMap(this);
			C = this.prClusterization;
		end

		function save (this, fileName, arg)
			arguments
				this(1,1)				ni.dataset.Dataset
				fileName(1,1)			string = string(missing)
				arg.thresholded(1,1)	logical = true
			end

			if ismissing(fileName)
				if ismissing(this.results.directory) && ismissing(this.results.fileName)
					fileName = "";
				elseif ismissing(this.results.directory)
					fileName = this.results.fileName + "_";
				elseif ismissing(this.results.fileName)
					fileName = this.results.directory + filesep;
				else
					fileName = this.results.directory + filesep + this.results.fileName + "_";
				end
				fileName = fileName + this.name + "." + this.contrast.type + ".dscalar.nii";
			end

			if arg.thresholded
				save@ni.dataset.Dataset(this, fileName);
			else
				save(this.prDataset, fileName);
			end
		end

		function saveTable (this, fileName, arg)
			arguments
				this(1,1)		ni.results.StatisticalMap
				fileName(1,1)	string = missing
				arg.Mode(1,1)	string {mustBeMember(arg.Mode, ["clusters", "basins", "peaks", "spm"])} = "spm"
			end

			if ~(strlength(fileName) > 0)
				[file, location] = uiputfile({'*.xlsx','Excel worksheet';'*.csv;*.tsv','Delimited text'});
				if isequal(file, 0), return; end
				fileName = fullfile(location, file);
			end

			if arg.Mode == "clusters"
				T = this.cluster.table;
			elseif arg.Mode == "basins"
				T = this.basin.table;
			elseif arg.Mode == "peaks"
				T = this.peak.table;
			else
				T = this.peak.table;
				T(:, ["Index", "Structure"]) = [];
				hdr = ["Structure", "Size", "ClusterUncorrectedP", "ClusterFweP", "ClusterTopoFdrP"];
				cltab = renamevars(this.cluster.table, ["Structure", "Size", "UncorrectedP", "FweP", "TopoFdrP"], hdr);
				if isempty(T)
					T = [cltab, T];
				else
					cltab = cltab(T.Cluster, hdr);
					cltab.Properties.RowNames = T.Properties.RowNames;
					T = [cltab, T];
					j = [false; T.Cluster(2:end) == T.Cluster(1:end-1)];
					T{j, 1:length(hdr)} = missing;
				end
				T(:, "Cluster") = [];
			end

			if endsWith(fileName, ".tsv")
				writetsv(T, fileName);
			else
				writetable(T, fileName);
			end
		end
	end

	methods (Access = protected)
		function mask = getMask (this)
			updateStatisticalMap(this);
			mask = this.prMask;
		end

		function setMask (this, mask)
			this.prMask = mask;
		end
	end

	methods (Access = private)
		function maskChanged (this, ~, ~)
			this.mustUpdateMask = true;
			notify(this, 'DataChanged');
		end

		function updateStatisticalMap (this, maskOnly)
			if this.updating
				return;
			end
			this.updating = true;
			clnp = onCleanup(@this.restoreUpdating);
			if this.mustUpdateMask
				updateMask(this);
				this.mustUpdateMask = false;
				this.mustUpdateHeight = true;
			end
			if nargin < 2 || maskOnly
				if this.mustUpdateHeight
					updateHeightThreshold(this);
					this.mustUpdateHeight = false;
					this.mustUpdateExtent = true;
				end
				if this.mustUpdateExtent
					updateExtentThreshold(this);
					this.mustUpdateExtent = false;
				end
			end
		end

		function restoreUpdating (this)
			this.updating = false;
		end

		function updateMask (this)
			% n = conjunction number
			% Conjunction Null (And) n = 1
			% Global Null (Or) n = nc
			if isa(this.contrast, 'ni.glm.contrast.Conjunction') && this.contrast.conjunctionType == ni.glm.contrast.ConjunctionType.Or
				this.n = length(this.contrast.contrast);
			else
				this.n = 1;
			end

			% Perform small volume correction within mask
			this.Rvol = this.contrastInfo.Rvol;
			this.Rsrf = this.contrastInfo.Rsrf;
			if any(this.prDataset.mask ~= this.prDataset.defaultMask)
				vol = isVolume(this.space.structure);
				if any(vol)
					maskMap = map(this.prDataset, 'Structures', vol, 'Collapse', true);
					this.Rvol = spm_resels_vol(int32(maskMap.mask), this.contrastInfo.FWHMvol)';
				end
				if ~all(vol)
					if isempty(this.results.smoothness.SSR)
						log.warn('Small volume correction for surface data not available for this model.\n');
					else
						maskMap = map(this.prDataset, 'Structures', ~vol, 'Collapse', true);
						this.Rsrf = ni.glm.Glm.surfaceSmoothness(maskMap.space.triangle, this.results.smoothness.SSR, maskMap.mask);
					end
				end
			end
			this.Rvol = this.Rvol(1:find(this.Rvol~=0,1,'last')); % eliminate null resel counts
			this.Rsrf = this.Rsrf(1:find(this.Rsrf~=0,1,'last')); % eliminate null resel counts
			this.STAT = char(this.contrast.type);
			this.volumeMask = reshape(structureMask(this.space, isVolume(this.space.structure)), 1, []);

			% Volume and surface are two families of tests, each with its own
			% search region: all corrections are done separately
			this.Svol = sum(this.prDataset.mask(:)' & this.volumeMask);
			this.Ssrf = sum(this.prDataset.mask(:)' & ~this.volumeMask);
		end

		function updateHeightThreshold (this)
			this.PsVol = voxelFdr(this, this.volumeMask);
			this.PsSrf = voxelFdr(this, ~this.volumeMask);

			% Get height threshold
			switch this.prThreshold.heightThresholdType
				case ni.results.ThresholdType.FWE % Family-wise false positive rate
					if isempty(this.Rvol)
						this.uVol = [];
					else
						this.uVol = spm_uc(this.prThreshold.heightThreshold, this.df, this.STAT, this.Rvol, this.n, this.Svol);
					end
					if isempty(this.Rsrf)
						this.uSrf = [];
					else
						this.uSrf = spm_uc(this.prThreshold.heightThreshold, this.df, this.STAT, this.Rsrf, this.n, this.Ssrf);
					end

				case ni.results.ThresholdType.FDR % False discovery rate
					%-Compute p-values for topological and voxel-wise FDR (all search voxels)
					this.uVol = voxelFdrThreshold(this, this.PsVol, this.volumeMask);
					this.uSrf = voxelFdrThreshold(this, this.PsSrf, ~this.volumeMask);

				case ni.results.ThresholdType.Uncorrected % No adjustment: p for conjunctions is p of the conjunction SPM
					this.uVol = spm_u(this.prThreshold.heightThreshold ^ (1/this.n), this.df, this.STAT);
					this.uSrf = this.uVol;
			end

			% Threshold the dataset at the computed critical threshold u
			if isempty(this.uVol)
				msk = this.prDataset.data(:)' >= this.uSrf;
			elseif isempty(this.uSrf)
				msk = this.prDataset.data(:)' >= this.uVol;
			else
				msk = this.prDataset.data(:)' >= this.uSrf;
				msk(this.volumeMask) = this.prDataset.data(this.volumeMask) >= this.uVol;
			end
			setMask(this, this.prDataset.mask & msk);
			this.prHeightMask = this.mask;

			% Reset clusterization
			this.prClusterization = ni.results.cluster.Clusterization(this, ...
				'minClusterExtent',	0, ...
				'minPeakDistance',	this.prThreshold.minPeakDistance, ...
				'minBasinSize',		this.prThreshold.minBasinSize, ...
				'minBasinDepth',	this.prThreshold.minBasinDepth, ...
				'minBasinVolume',	this.prThreshold.minBasinVolume);

			% Peak FDR
			this.PpVol = peakFdr(this, this.uVol, this.Rvol, this.volumeMask);
			this.PpSrf = peakFdr(this, this.uSrf, this.Rsrf, ~this.volumeMask);

			% Cluster FDR
			if this.n == 1
				isVolumeClu = isVolumeCluster(this);
				this.PcVol = clusterFdr(this, this.uVol, this.Rvol, this.contrastInfo.V2Rvol, isVolumeClu);
				this.PcSrf = clusterFdr(this, this.uSrf, this.Rsrf, this.contrastInfo.V2Rsrf, ~isVolumeClu);
			else
				this.PcVol = [];
				this.PcSrf = [];
			end
		end

		function updateExtentThreshold (this)
			setMask(this, this.prHeightMask);
			this.prClusterization.options.minClusterExtent = 0;
			setClusterExtentThreshold(this.prClusterization, []);
			useExtent = any(this.mask) && this.prThreshold.extentThreshold < 1;
			if useExtent && this.n > 1 && this.prThreshold.extentThresholdType == ni.results.ThresholdType.FDR
				% As in SPM, clusters of conjunctions have no FDR
				log.warn('The FDR of clusters is not available for conjunctions: the extent threshold is ignored. Use FWE or Uncorrected.');
				useExtent = false;
			end
			if useExtent
				computeStats(this.prClusterization.cluster);
				switch this.prThreshold.extentThresholdType
					case ni.results.ThresholdType.Uncorrected
						p = [this.prClusterization.cluster.uncorrectedP];
					case ni.results.ThresholdType.FWE
						p = [this.prClusterization.cluster.fweP];
					case ni.results.ThresholdType.FDR
						p = [this.prClusterization.cluster.topoFdrP];
				end

				% The same extent has different p-values in the volume and on
				% the surface: each has its own critical extent, i.e. the
				% extent of its smallest significant cluster
				k = this.prClusterization.clusterSize;
				isVolume = isVolumeCluster(this);
				extent = zeros(size(k));
				for family = [true, false]
					inFamily = isVolume == family;
					extent(inFamily) = min([k(inFamily & p < this.prThreshold.extentThreshold), Inf]);
				end
				setClusterExtentThreshold(this.prClusterization, extent);
			end
			this.prClusterization.options.minClusterExtent = this.prThreshold.minClusterExtent;
			setMask(this, this.prClusterization.clusterMap ~= 0);
		end

		function flag = isVolumeCluster (this)
			% Whether each of the current clusters is in the volume: no cluster
			% has both voxels and vertices
			clu = this.prClusterization.clusterMap(:);
			flag = false(1, max([clu; 0]));
			flag(clu(clu > 0 & this.volumeMask(:))) = true;
		end

		function Ps = voxelFdr (this, family)
			% Sorted p-values of all the elements of the volume, or of the surface
			Z = this.prDataset.data(this.prDataset.mask(:)' & family);
			if isempty(Z)
				Ps = [];
			else
				Ps = sort(spm_z2p(Z, this.df, this.STAT, this.n));
				Ps = Ps(:);
			end
		end

		function u = voxelFdrThreshold (this, Ps, family)
			% As spm_uc_FDR, but the threshold is one of the values of the map:
			% computing it from its p-value, rounding could exclude that value
			S = numel(Ps);
			i = find(Ps <= (1:S)' / S * this.prThreshold.heightThreshold, 1, 'last');
			if isempty(i)
				u = Inf;
			else
				Z = sort(this.prDataset.data(this.prDataset.mask(:)' & family), 'descend');
				u = Z(i);
			end
		end

		function Ps = peakFdr (this, u, R, family)
			% Code modified from spm_uc_peakFDR.m
			% Copyright (C) 2009-2013 Wellcome Trust Centre for Neuroimaging
			% Justin Chumbley & Guillaume Flandin
			% $Id: spm_uc_peakFDR.m 5224 2013-02-01 12:19:17Z guillaume $

			if isempty(R)
				Ps = [];
				return;
			end

			% Get values of peaks after thresholding
			% The p-values below only hold above the height threshold
			index = peaks(this.prDataset);
			Z = this.prDataset.data(index(family(index)));
			Z = Z(Z >= u);

			% Expected Euler characteristic for level ui
			[~,~,Eu] = spm_P_RF(1, 0, u, this.df, this.STAT, R, this.n);

			% Expected Euler characteristic for level Z(i)
			Ez = zeros(1,numel(Z));
			for i = 1:length(Z)
				[~,~,Ez(i)] = spm_P_RF(1, 0, Z(i), this.df, this.STAT, R, this.n);
			end

			% Uncorrected p-value for peaks using Random Field Theory
			Ps = sort(Ez(:) ./ Eu(:), 'ascend');
		end

		function Ps = clusterFdr (this, u, R, V2R, family)
			% Code modified from spm_uc_clusterFDR.m
			% Copyright (C) 2009-2013 Wellcome Trust Centre for Neuroimaging
			% Justin Chumbley & Guillaume Flandin
			% $Id: spm_uc_clusterFDR.m 5809 2013-12-20 14:30:22Z guillaume $

			if isempty(R)
				Ps = [];
				return;
			end

			% Compute cluster sizes
			N = this.prClusterization.clusterSize(family);
			N = N .* V2R;

			% Compute uncorrected p-values based on N using Random Field Theory
			Ps = zeros(1,numel(N));
			for i = 1:length(N)
				[~, Ps(i)] = spm_P_RF(1, N(i), u, this.df, this.STAT, R, this.n);
			end
			Ps = sort(Ps(:), 'ascend');
		end
	end

	methods (Access = ?ni.results.cluster.Cluster)
		function p = computeClusterStats (this, cluster)
			peakObj = arrayfun(@(x)x.peak(1), cluster);
			isVolume = this.volumeMask([peakObj.index]);
			p = NaN(length(cluster), 5);
			for i=1:length(cluster)
				p(i,1) = spm_P(1, 0, peakObj(i).value, this.df, this.STAT, 1, this.n);  % uncorrected p value
				if isVolume(i)
					k = cluster(i).size * this.contrastInfo.V2Rvol;
					[p(i,3), p(i,2)] = spm_P(1, k, this.uVol, this.df, this.STAT, this.Rvol, this.n, this.Svol);  % corrected {based on K}
					p(i,5) = spm_P_clusterFDR(k, this.df, this.STAT, this.Rvol, this.n, this.uVol, this.PcVol); % based on K (topoFDR)
				else
					k = cluster(i).size * this.contrastInfo.V2Rsrf;
					[p(i,3), p(i,2)] = spm_P(1, k, this.uSrf, this.df, this.STAT, this.Rsrf, this.n, this.Ssrf);  % corrected {based on K}
					p(i,5) = spm_P_clusterFDR(k, this.df, this.STAT, this.Rsrf, this.n, this.uSrf, this.PcSrf); % based on K (topoFDR)
				end
			end

			% When the expected number of clusters is numerically zero, as for
			% very large ones, spm_P gives NaN instead of zero
			p(isnan(p(:,3)),3) = 0;

			% Equivalent Z-variate
			v = p(:,1) < eps*10;
			p(v,1) = Inf;
			p(~v,1) = spm_invNcdf(1 - p(~v,1));
		end
	end

	methods (Access = ?ni.results.cluster.Peak)
		function p = computePeakStats (this, peak)
			% Compute peak-level statistics
			p = NaN(length(peak), 5);
			for i=1:length(peak)
				value = peak(i).value;
				p(i,2) = spm_P(1, 0, value,   this.df, this.STAT, 1, this.n); % uncorrected p value
				if this.volumeMask(peak(i).index)
					p(i,3) = spm_P(1, 0, value,   this.df, this.STAT, this.Rvol, this.n, this.Svol);          % FWE-corrected {based on Z}
					p(i,4) = spm_P_FDR(value,     this.df, this.STAT,			 this.n, this.PsVol);			% voxel FDR-corrected
					p(i,5) = spm_P_peakFDR(value, this.df, this.STAT, this.Rvol, this.n, this.uVol, this.PpVol);	% based on Z (topoFDR)
				else
					p(i,3) = spm_P(1, 0, value,   this.df, this.STAT, this.Rsrf, this.n, this.Ssrf);          % FWE-corrected {based on Z}
					p(i,4) = spm_P_FDR(value,     this.df, this.STAT,			 this.n, this.PsSrf);			% voxel FDR-corrected
					p(i,5) = spm_P_peakFDR(value, this.df, this.STAT, this.Rsrf, this.n, this.uSrf, this.PpSrf);	% based on Z (topoFDR)
				end
			end

			% Equivalent Z-variate
			v = p(:,2) < eps*10;
			p(v,1) = Inf;
			p(~v,1) = spm_invNcdf(1 - p(~v,2));
		end
	end

	methods (Access = ?ni.results.contrast.ContrastResults)
		function p = computeContrastStats (this, value)
			updateStatisticalMap(this, false);
			p = NaN(length(value), 5);
			for i=find(~isnan(value(:)'))
				p(i,2) = spm_P(1, 0, value(i), this.df, this.STAT, 1, this.n);             % uncorrected p value
			end

			% Equivalent Z-variate
			v = p(:,2) < eps*10;
			p(v,1) = Inf;
			p(~v,1) = spm_invNcdf(1 - p(~v,2));
		end
	end

	methods (Access = ?ni.results.cluster.Clusterization)
		function data = getRawData (this)
			data = this.prDataset.data(:)';
		end

		function mask = getHeightMask (this)
			mask = this.prHeightMask;
		end
	end
end
