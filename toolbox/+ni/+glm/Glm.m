classdef (Abstract) Glm < matlab.mixin.Heterogeneous & matlab.mixin.Copyable
	properties (Access = public, AbortSet)
		options
	end

	properties (GetAccess = public, SetAccess = private, Dependent)
		designMatrix
	end

	properties (Access = public, AbortSet, Dependent)
		data(:,:)
	end

	properties (Access = public, AbortSet)
		structure(1,:)		ni.reference.dataset.Map
	end

	properties (Access = private, Transient)
		prDesignMatrix		= []
	end

	methods (Access = protected)
		function this = Glm (options)
			this.options = options;
		end
	end

	methods
		function designMatrix = get.designMatrix (this)
			if isempty(this.prDesignMatrix)
				this.prDesignMatrix = buildDesignMatrix(this);
			end
			designMatrix = this.prDesignMatrix;
		end

		function set.options (this, options)
			this.options = checkOptions(this, options);
			designChanged(this);
		end

		function data = get.data (this)
			data = getData(this);
		end

		function set.data (this, data)
			setData(this, data);
		end
	end

	methods (Access = public, Sealed)
		function flush (this)
			for i=1:numel(this)
				this(i).prDesignMatrix = [];
			end
		end
	end

	methods (Access = protected, Sealed)
		function designChanged (this)
			flush(this);
		end
	end

	methods (Access = protected)
		function options = checkOptions (this, options)
			arguments
				this(1,1)		ni.glm.Glm %#ok<INUSA>
				options(1,1)	ni.glm.GlmOptions
			end
		end
	end

	methods (Access = protected)
		function dm = buildDesignMatrix (this)
			dm = ni.glm.dm.DesignMatrix(ni.glm.dm.Block.empty, this);
		end
	end

	methods (Access = protected, Abstract)
		data = getData (this)
		setData (this, data)
		SPM = glm2spm (this, arg)
	end

	methods (Access = public, Sealed)
		function R = estimate (this, varargin)
			R = ni.results.Results.empty;
			for i=1:length(this)
				% Load and preprocess data
				[dataset, dat, g, gSF] = loadAndPreprocessData(this(i));

				% Estimate model
				R(i) = estimateGlm(this(i), dataset, dat, g, gSF);

				% Save results
				if nargin > 1
					save(R(i), varargin{:});
				end
			end
		end

		function flag = isVolumeGlm (this)
			if isempty(this.data)
				flag = true;
			elseif hasVolumes(this.data(1))
				D = getDataset(this.data(1));
				s = D.space.structure;
				flag = isscalar(s) && isa(s, 'ni.types.structures.VoxelSet') ...
					&& isequal(s.voxelList, 1:prod(D.space.volume.numVoxels));
			else
				flag = false;
			end
		end

		function SPM = toSPM (G, arg)
			arguments
				G(1,1)						ni.glm.Glm
				arg.designOnly(1,1)			logical = true
				arg.splitHemispheres(1,1)	logical = false
				arg.subject(1,1)			string = string(missing)
			end

			SPM = glm2spm(G, arg);
		end
	end

	methods (Access = ?ni.results.internal.ResultsIo, Sealed)
		function dataset = reloadData (this, parameter, g, gSF)
			% Load and copy original dataset
			dataset = copy(getDataset(this.data), 'CopyData', true, 'DataType', datatype.Double);

			% Apply masking taking information from parameter images
			dataset = commonSpace([dataset(:); parameter]);
			dataset(end) = [];

			% Denoise according to options
			dataset = denoiseDataset(this, dataset);

			% Scale and concatenate
			scaleData(this, dataset, g, gSF, false);
			dataset = concat(dataset);
		end

		function K = getGlmFilter (this)
			K = getFilter(this);
		end
	end

	methods (Access = protected)
		function [dataset, dat, g, gSF] = loadAndPreprocessData (this)
			% Load and copy original dataset
			dataset = copy(getDataset(this.data), 'CopyData', true, 'DataType', datatype.Double);

			% Mask zeros and denoise according to options
			maskDataset(this, dataset);
			dataset = denoiseDataset(this, dataset);

			if this.options.smoothing == 0
				% If no smoothing specified, compute globals, scale,
				% concatenate, and mask unsmoothed data
				[g, gSF] = computeGlobals(this, dataset);
				scaleData(this, dataset, g, gSF, true);
				dataset = concat(dataset);

				% Return unsmoothed dataset and data
				dat = double(value(dataset.data));
			else
				% Smooth data first
				smoothedDataset = smooth(dataset, this.options.smoothing, 'precomputedDistances', this.options.precomputedDistances);

				% Compute globals and scale
				[g, gSF] = computeGlobals(this, smoothedDataset);
				scaleData(this, smoothedDataset, g, gSF, true);
				scaleData(this, dataset, g, gSF, false);

				% Apply same mask to smoothed and unsmoothed data
				for i=1:length(dataset)
					dataset(i).mask = smoothedDataset(i).mask;
				end

				% Concatenate data
				smoothedDataset = concat(smoothedDataset);
				dataset = concat(dataset);

				% Return unsmoothed dataset and smoothed data
				dat = double(value(smoothedDataset.data));
			end
		end

		function maskDataset (this, dataset)
			for i=1:length(dataset)
				msk = dataset(i).mask;

				% Remove voxels with constant values
				if size(dataset(i).data,1) > 1
					msk = msk & any(diff(value(dataset(i).data),1,1),1);
				end

				% Remove voxels with zero values
				if this.options.maskZeros
					msk = msk & all(value(dataset(i).data) ~= 0, 1);
				end

				% Apply mask
				dataset(i).mask = msk;
			end
		end

		function D = denoiseDataset (~, D)
		end

		function [g, gSF] = computeGlobals (this, dataset)
			g = cell(size(dataset));
			for i=1:length(dataset)
				% Read and mask raw data
				dat = dataset(i).data(:,:);
				dat(:, ~dataset(i).mask) = NaN;

				% Compute global variate and implicitly mask volume data
				if isVolumeGlm(this) && this.options.volumeGlobalThreshold > 0
					dat(dat <= doComputeGlobals(dat) / 8) = NaN;
				end
				g{i} = doComputeGlobals(dat);
			end
			gSF = computeScaleFactors(this, g);

			function g = doComputeGlobals (data)
				g = mean(data, 2, 'omitnan');
			end
		end

		function gSF = computeScaleFactors (this, g)
			gSF = cell(size(g));
			for i=1:length(g)
				if this.options.globalScaling
					gSF{i} = 100 ./ g{i};
				else
					gSF{i} = ones(size(g{i}));
				end
			end
		end

		function scaleData (this, dataset, g, gSF, applyMaskThreshold)
			for i=1:length(dataset)
				% Read and mask raw data
				dat = dataset(i).data(:,:);
				dat(:, ~dataset(i).mask) = NaN;
				dat = dat .* gSF{i};

				%-Masking threshold, as proportion of globals
				if applyMaskThreshold && isVolumeGlm(this) && this.options.volumeGlobalThreshold > 0
					threshold = g{i} .* gSF{i} .* this.options.volumeGlobalThreshold;
					dataset(i).mask(any(dat <= threshold, 1)) = false;
					%dat(:, any(dat <= threshold, 1)) = NaN;
				end
				dataset(i).data(:,:) = dat;
			end
		end

		function applyMaskThreshold (this, dataset, g, gSF)
			if isVolumeGlm(this) && this.options.volumeGlobalThreshold > 0
				for i=1:length(dataset)
					threshold = g{i} .* gSF{i} .* this.options.volumeGlobalThreshold;
					dataset(i).mask(any(dat <= threshold, 1)) = false;
					%dat(:, any(dat <= threshold, 1)) = NaN;
				end
			end
		end

		function R = estimateGlm (this, dataset, data, g, gSF)
			% Evoke ReML for hyperparameter estimation
			xVi = estimateNonSphericity(this, data);

			% Get weight/whitening matrix:  W*W' = inv(V)
			W = spm_sqrtm(spm_inv(xVi.V));
			W = W.*(abs(W) > 1e-6);

			% Estimate weighted least squares
			WLS = weightedLeastSquares(this, data, W);

			% Design space and projector matrix [pseudoinverse] for WLS
			WLS.xX.W = sparse(W);
			erdf = spm_SpUtil('trRV', WLS.xX.xKXs);            % error df
			if round(erdf) < 1
				error('ni:glm:df', 'No residual degrees of freedom: the design has %d scans and %d columns.', size(data,1), this.designMatrix.numColumns);
			end

			% Use non-sphericity xVi.V to compute [effective] degrees of freedom
			WLS.xX.V		= spm_filter(WLS.xX.K, spm_filter(WLS.xX.K, W * xVi.V * W')'); % KWVW'K'
			[trRV, trRVRV]	= spm_SpUtil('trRV', WLS.xX.xKXs, WLS.xX.V);    % trRV (for X)
			WLS.xX.trRV		= trRV;                                     % <R'*y'*y*R>
			WLS.xX.trRVRV	= trRVRV;                                   %-Satterthwaite
			WLS.xX.erdf		= trRV^2/trRVRV;                            % approximation
			WLS.xX.Bcov		= WLS.xX.pKX * WLS.xX.V * WLS.xX.pKX';      % Cov(beta)

			% Initialise standardised residual images
			ResMS			= WLS.ResSS / WLS.xX.trRV;
			resI			= WLS.res ./ sqrt(WLS.ResSS / erdf);
			if this.options.maxResiduals > 0 && this.options.maxResiduals < size(data,1)
				iRes		= round(linspace(1, size(data,1), this.options.maxResiduals));
				resI		= resI(iRes,:);
			end

			% Estimate smoothness
			[smoothness, rpv] = estimateSmoothness(this, dataset.space, resI, [dataset.dim(1), erdf]);

			% Concatenate beta, ResMS, and VRpv into a single results dataset
			% Returns other parameters to save
			rows			= ni.types.dimensions.Maps;
			mapName			= "beta (" + num2str((1:size(WLS.beta,1))', '%04d') + ") - " + this.designMatrix.Xname';
			rows.map		= ni.types.Map(mapName);
			beta			= ni.dataset.Dataset(rows, dataset.space, WLS.beta);
			rows.map		= ni.types.Map("ResMS");
			resMS			= ni.dataset.Dataset(rows, dataset.space, ResMS);

			% Prepare results
			xX = rmfield(WLS.xX, 'X');

			% Create results
			R = ni.results.Results(this, dataset, g, gSF, beta, resMS, xX, xVi, smoothness, rpv);
		end

		function xVi = estimateNonSphericity (this, data)
			xVi = getAutoCorrelationStructure(this);
			if isfield(xVi, 'V')
				return;
			end

			WLS = weightedLeastSquares(this, data);

			%-Effects of interest contrast
			iX0	 = getNullColumns(this);
			xCon = spm_FcUtil('Set', 'effects of interest', ...
				'F', 'iX0', iX0, WLS.xX.xKXs);
			if isempty(xCon.c)		% Force all voxels to enter non-sphericity
				trMV	= 1;
				Hsqr	= Inf;
			else
				X1o		= spm_FcUtil('X1o', xCon, WLS.xX.xKXs);
				Hsqr	= spm_FcUtil('Hsqr', xCon, WLS.xX.xKXs);
				trMV	= spm_SpUtil('trMV', X1o);
			end
			trRV		= spm_SpUtil('trRV', WLS.xX.xKXs);

			%-Threshold for voxels entering non-sphericity estimates
			xVi.UFp		= this.options.ufp;
			UF			= spm_invFcdf(1 - xVi.UFp, [trMV, trRV]);

			%-F-threshold & accumulate spatially whitened Y*Y'
			j			= sum((Hsqr * WLS.beta).^2,1) / trMV > UF * WLS.ResSS / trRV;
			s			= nnz(j);
			if ~s
				warning('Please check your data: There are no significant voxels.');
				j(:)	= true;
				s		= length(j);
			end
			q			= spdiags(sqrt(trRV ./ WLS.ResSS(j)'), 0, s, s);
			Y			= double(data(:,j)) * q;
			Cy			= Y * Y';
			Cy			= Cy / s;   %-Sample covariance matrix

			%-ReML for separable designs and covariance components
			if isstruct(WLS.xX.K)
				m		= length(xVi.Vi);
				h		= zeros(m,1);
				nscan	= size(Y,1);
				V		= sparse(nscan, nscan);
				for i = 1:length(WLS.xX.K)

					% extract blocks from bases
					q	= WLS.xX.K(i).row;
					p	= [];
					Qp	= {};
					for j = 1:m
						if nnz(xVi.Vi{j}(q,q))
							Qp{end + 1} = xVi.Vi{j}(q,q); %#ok<AGROW>
							p           = [p j]; %#ok<AGROW>
						end
					end

					% design space for ReML (with confounds in filter)
					Xp = WLS.xX.X(q,:);
					try %#ok<TRYNC>
						Xp = [Xp WLS.xX.K(i).X0]; %#ok<AGROW>
					end

					% ReML
					[Vp,hp] = spm_reml(Cy(q,q), Xp, Qp);
					V(q,q)  = V(q,q) + Vp; %#ok<SPRIX>
					h(p)    = hp;
				end
			else
				[V,h] = spm_reml(Cy, WLS.xX.X, xVi.Vi);
			end

			%-Normalize non-sphericity and save hyperparameters
			V      = V * size(Y,1) / trace(V);
			xVi.h  = h;
			xVi.V  = V;
			xVi.Cy = Cy;
		end

		function WLS = weightedLeastSquares (this, data, W)
			%-Compute Hsqr and F-threshold under i.i.d.
			nscan		= size(data, 1);
			if nargin < 3
				W		= speye(nscan, nscan);
			end
			WLS.xX.X		= this.designMatrix.X;
			WLS.xX.K		= getFilter(this);
			WLS.xX.xKXs		= spm_sp('Set', spm_filter(WLS.xX.K, W * WLS.xX.X));
			WLS.xX.xKXs.X	= full(WLS.xX.xKXs.X);
			WLS.xX.pKX		= spm_sp('x-', WLS.xX.xKXs);

			%-Remove filter confounds
			KWY = spm_filter(WLS.xX.K, W * double(data(:,:)));

			%-Ordinary Least Squares estimation
			WLS.beta = WLS.xX.pKX * KWY;				%-Parameter estimates
			if isempty(KWY)
				WLS.res	= zeros(nscan, 0);
			else
				WLS.res	= spm_sp('r', WLS.xX.xKXs, KWY);	%-Residuals
			end
			WLS.ResSS = sum(WLS.res.^2, 1);				%-Residual SSQ
		end

		function iX0 = getNullColumns (this)
			% Columns that are not tested, when selecting the voxels used to
			% estimate non-sphericity
			iX0 = find(~this.designMatrix.ofInterest);
		end

		function xVi = getAutoCorrelationStructure (this)
			nscan = [this.designMatrix.block.numRows];
			switch this.options.serialCorrelation
				case "AR(1)"
					xVi.Vi		= spm_Ce('ar', nscan, 0.2);
					xVi.form	= 'AR(0.2)';
				otherwise
					xVi.V		= speye(sum(nscan));
					xVi.form	= 'i.i.d';
			end
		end

		function K = getFilter (~)
			K = 1;
		end
	end

	methods (Access = protected, Sealed)
		function SPM = configureSpm (this, SPM, arg)
			if ~ismissing(arg.subject)
				SPM.designinfo.subject = char(arg.subject);
				SPM.designinfo.space = 'MNI152';
			end
			if ~arg.designOnly
				dset = copy(getDataset(this.data), 'CopyData', true, 'DataType', datatype.Double);
				SPM.xY.VY = ni.spm12.vol.open(dset, 'splitHemispheres', arg.splitHemispheres);
				[g, gSF] = computeGlobals(this, dset);
				SPM.xGX.rg = cat(1, g{:});
				SPM.xGX.gSF = cat(1, gSF{:});
				for i=1:length(SPM.xY.VY)
					SPM.xY.VY(i).pinfo(1) = SPM.xGX.gSF(i);
				end
				if isVolumeGlm(this) && ~isfield(SPM.xM, 'TH') && isfield(SPM.xM, 'gMT')
					SPM.xM.TH = SPM.xGX.rg .* SPM.xGX.gSF * SPM.xM.gMT;
				end
				SPM = repmat(SPM, 1, size(SPM.xY.VY,2));
				for i=1:length(SPM)
					SPM(i).xY.VY = SPM(i).xY.VY(:,i);
				end
			end
		end
	end


	methods (Access = private)
		function [smth, rpv] = estimateSmoothness (this, space, resI, df)
			smth = struct( ...
				'Rvol',		[], ...
				'FWHMvol',	[], ...
				'V2Rvol',	[], ...
				'Rsrf',		[], ...
				'FWHMsrf',	[], ...
				'V2Rsrf',	[], ...
				'SSR',		[]);

			if isVolumeGlm(this)
				resIMap = NaN(prod(space.volume.numVoxels), size(resI,1));
				resIMap(space.structure.voxelList,:) = resI';
				resIMap = reshape(resIMap, [space.volume.numVoxels, size(resI,1)]);
				mask = false(space.volume.numVoxels);
				mask(space.structure.voxelList) = true;
				[smth.FWHMvol, rpv, smth.Rvol] = ...
					ni.glm.Glm.estimateVolumeSmoothness(mask, resIMap, df);
				smth.V2Rvol = 1 / prod(smth.FWHMvol(space.volume.numVoxels > 1));
				rpv = rpv(mask)';
				return
			end

			resI = ni.dataset.Dataset(ni.types.dimensions.Maps(size(resI,1)), space, resI);
			rpv = ni.dataset.Dataset(ni.types.dimensions.Maps("VRpv"), space, NaN(1, space.dim));
			vol = isVolume(space.structure);
			if any(vol)
				resIMap = map(resI, 'Structures', vol, 'Collapse', true);
				VRpvMap = map(rpv, 'Structures', vol, 'Collapse', true);
				[smth.FWHMvol, VRpvMap.data, smth.Rvol] = ...
					ni.glm.Glm.estimateVolumeSmoothness(resIMap(1).mask, cat(4, resIMap.data), df);
				smth.V2Rvol = 1 / prod(smth.FWHMvol(resIMap(1).space.numVoxels > 1));
			end
			if ~all(vol)
				resIMap = map(resI, 'Structures', ~vol, 'Collapse', true);
				VRpvMap = map(rpv, 'Structures', ~vol, 'Collapse', true);
				smth.SSR = ni.glm.Glm.surfaceSSR(resIMap(1).space.triangle, cat(2, resIMap.data), df);
				[smth.Rsrf, VRpvMap.data] = ...
					ni.glm.Glm.surfaceSmoothness(resIMap(1).space.triangle, smth.SSR, resIMap(1).mask);
				smth.FWHMsrf = [1 1 1] * (1/mean(VRpvMap.data(resIMap(1).mask))).^(1/3);
				smth.V2Rsrf = 1 / prod(smth.FWHMsrf(1:3));
			end
			rpv = value(rpv.data);
		end
	end

	methods (Access = public, Static)
		function [R, rpv] = surfaceSmoothness(M, SSR, T)
			% Returns the RESEL counts of a search volume on a surface mesh
			% FORMAT [R, RPV] = spm_mesh_resels(M,T,[S])
			% M        - a [nx3] faces array (#faces = n)
			% SSR      - as returned by surfaceSSR(M, S)
			% T        - a [mx1] logical vector (#vertices = m) defining search volume
			%
			% R        - a [1xD] array of RESEL counts {adimensional}
			% RPV      - a [mx1] vector of RESELs per vertex

			% Guillaume Flandin
			% $Id: spm_mesh_resels.m 6678 2016-01-14 18:23:33Z guillaume $
			D = 2;

			%-Compute edges
			M      = sort(M,2); % so that ismember(M...,E,'rows') works later
			E      = unique([M(:,[1 2]);M(:,[2 3]);M(:,[1 3])],'rows');

			%-Lipschitz-Killing Curvature (LKC)
			LKC    = zeros(1,3);

			%-Vertices contribution
			LKC(1) = LKC(1) + sum(T);

			%-Edges contribution
			TE     = all(T(E),2);

			LKC(1) = LKC(1) - sum(TE);
			LKC(2) = LKC(2) + sum(SSR(TE));

			%-Triangles contribution
			TM     = all(T(M),2);
			% [E,I,J] = unique([M(:,[1 2]);M(:,[2 3]);M(:,[1 3])],'rows');
			% SSR = reshape(SSR(J),[],3); SSR = SSR(TM,:); A = spm_mesh_area(SSR',true);
			[~,l]  = ismember(M(TM,[1 2]),E,'rows'); l12 = SSR(l);
			[~,l]  = ismember(M(TM,[1 3]),E,'rows'); l13 = SSR(l);
			[~,l]  = ismember(M(TM,[2 3]),E,'rows'); l23 = SSR(l);
			A      = spm_mesh_area([l12 l13 l23]',true);

			LKC(1) = LKC(1) + sum(TM);
			LKC(2) = LKC(2) - sum(l12 + l13 + l23) / 2;
			LKC(3) = LKC(3) + sum(A);

			%-RESELS per vertex
			if nargout > 1
				rpv = zeros(size(T));
				for i=1:3
					rpv = rpv + accumarray(M(TM,i),A,[size(T,1) 1]);
				end
				rpv = rpv / 3; % each triangle contributes a third to each of its vertices
				% (sum(A)==sum(RPV))
				rpv = rpv / sqrt((4*log(2))^D);
			end

			%-RESEL Counts
			R      = LKC ./ sqrt((4*log(2)).^(0:D));
		end

		function SSR = surfaceSSR(M, S, ndf)
			%-Compute (standardised) residual sum of squares of differences along edges

			% Guillaume Flandin
			% $Id: spm_mesh_resels.m 6678 2016-01-14 18:23:33Z guillaume $

			%-Compute edges
			%--------------------------------------------------------------------------
			M      = sort(M,2); % so that ismember(M...,E,'rows') works later
			E      = unique([M(:,[1 2]);M(:,[2 3]);M(:,[1 3])],'rows');

			%-Compute (standardised) residual sum of squares of differences along edges
			%--------------------------------------------------------------------------
			SSR    = S(E',:);
			SSR    = reshape(SSR',size(SSR,2),2,[]);
			SSR    = mean(squeeze((SSR(:,1,:) - SSR(:,2,:)).^2),1)';
			SSR    = SSR * (ndf(1)/ndf(2)); % see comment in spm_est_smoothness.m
			SSR    = sqrt(SSR);
		end

		function [FWHM, rpv, R] = estimateVolumeSmoothness(VM, V, ndf)
			% Estimation of smoothness based on [residual] images

			% Stefan Kiebel, Tom Nichols
			% $Id: spm_est_smoothness.m 4136 2010-12-09 22:22:28Z guillaume $

			%-Initialise
			if any(isnan(ndf))
				ndf = [size(V,4) size(V,4)];  % Assume full df
			end
			n_full	= ndf(1);
			edf		= ndf(2);

			%-Initialise RESELS per voxel image
			dim		= size(VM);
			rpv	= NaN(dim);

			%-Dimensionality of image
			D = 3 - sum(dim == 1);
			if D == 0
				FWHM = [Inf Inf Inf];
				R    = [0 0 0];
				return;
			end

			%-Find voxels within mask
			%--------------------------------------------------------------------------
			[Ix,Iy,Iz] = ndgrid(1:dim(1), 1:dim(2), 1:dim(3));
			Ix = Ix(VM~=0); Iy = Iy(VM~=0); Iz = Iz(VM~=0);

			%-Compute covariance of derivatives
			%--------------------------------------------------------------------------
			L     = zeros(size(Ix,1),D,D);
			ssq   = zeros(size(Ix,1),1);
			for i = 1:size(V,4)

				[d,dx,dy,dz] = spm_sample_vol(V(:,:,:,i),Ix,Iy,Iz,1);

				% sum of squares
				%----------------------------------------------------------------------
				ssq  = ssq + d.^2;

				% covariance of finite differences
				%----------------------------------------------------------------------
				if D >= 1
					L(:,1,1) = L(:,1,1) + dx.*dx;
				end
				if D >= 2
					L(:,1,2) = L(:,1,2) + dx.*dy;
					L(:,2,2) = L(:,2,2) + dy.*dy;
				end
				if D >= 3
					L(:,1,3) = L(:,1,3) + dx.*dz;
					L(:,2,3) = L(:,2,3) + dy.*dz;
					L(:,3,3) = L(:,3,3) + dz.*dz;
				end
			end

			%-Scale sum into an average (and account for DF)
			% The standard result uses normalised residuals e/sqrt(RSS) and
			%
			%  \hat\Lambda = grad(e/sqrt(RSS))' * grad(e/sqrt(RSS))
			%
			% In terms of standardized residuals e/sqrt(RMS) this is
			%
			%  \hat\Lambda = (1/DF) * grad(e/sqrt(RMS))' * grad(e/sqrt(RMS))
			%
			% but both of these expressions assume that the RSS or RMS correspond to
			% the full set of residuals considered.  However, spm_spm only considers
			% upto MAXRES residual images.  To adapt, re-write the above as a scaled
			% average over n scans
			%
			%  \hat\Lambda = (n/DF) * ( (1/n) * grad(e/sqrt(RMS))' * grad(e/sqrt(RMS)) )
			%
			% I.e. the roughness estimate \hat\Lambda is an average of outer products
			% of standardized residuals (where the average is over scans), scaled by
			% n/DF. Hence, we can use only a subset of scans simply by replacing this
			% last average term with an average over the subset.
			%
			% See Hayasaka et al, p. 678, for more on estimating roughness with
			% standardized residuals (e/sqrt(RMS)) instead of normalised residuals
			% (e/sqrt(RSS)). Note that the names arise from the fact that
			% sqrt(RSS) = sqrt(r'*r) is norm(r), while sqrt(RMS) = sqrt(r'*r/edf)
			% is the unbiased (ReML) estimate of the standard deviation.
			%--------------------------------------------------------------------------
			L  = L/size(V,4);     % Average
			L  = L*(n_full/edf);  % Scale


			%-Evaluate determinant (and xyz components for FWHM)
			%--------------------------------------------------------------------------
			if D == 1
				resel_xyz = L;
				resel_img = L;
			end
			if D == 2
				resel_xyz = [L(:,1,1) L(:,2,2)];
				resel_img = L(:,1,1).*L(:,2,2) - ...
					L(:,1,2).*L(:,1,2);
			end
			if D == 3
				resel_xyz = [L(:,1,1) L(:,2,2)  L(:,3,3)];
				resel_img = L(:,1,1).*L(:,2,2).*L(:,3,3) + ...
					L(:,1,2).*L(:,2,3).*L(:,1,3)*2 - ...
					L(:,1,1).*L(:,2,3).*L(:,2,3) - ...
					L(:,1,2).*L(:,1,2).*L(:,3,3) - ...
					L(:,1,3).*L(:,2,2).*L(:,1,3);
			end
			resel_img(resel_img<0) = 0;
			% Convert det(Lambda) and diag(Lambda) to units of resels
			resel_img = sqrt(resel_img/(4*log(2))^D);
			resel_xyz = sqrt(resel_xyz/(4*log(2)));

			%-Write Resels Per Voxel image
			%--------------------------------------------------------------------------
			rpv = NaN(size(VM));
			rpv(VM~=0) = resel_img;

			%-(unbiased) RESEL estimator and Global equivalent FWHM
			% where we desire FWHM with components proportional to 1./mean(resel_xyz),
			% but scaled so prod(1./FWHM) agrees with (the unbiased) mean(resel_img).
			%--------------------------------------------------------------------------
			i     = isnan(ssq) | ssq < sqrt(eps);
			resel_img = mean(resel_img(~i,:));
			resel_xyz = mean(resel_xyz(~i,:));

			RESEL = resel_img^(1/D)*(resel_xyz/prod(resel_xyz)^(1/D));
			FWHM  = full(sparse(1,1:D,1./RESEL,1,3));
			FWHM(isnan(FWHM)) = 0;
			FWHM(~FWHM) = 1;

			%-resel counts for search volume (defined by mask)
			%--------------------------------------------------------------------------
			% R0   = spm_resels_vol(VM,[1 1 1])';
			% R    = R0.*(resel.^([0:3]/3));
			% OR
			R = spm_resels_vol(int32(VM), FWHM)';
		end
	end
end

