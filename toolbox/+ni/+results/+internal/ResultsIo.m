classdef (Abstract) ResultsIo < handle & ni.types.Results
	properties (GetAccess = public, SetAccess = immutable)
		glm					ni.glm.Glm {mustBeScalarOrEmpty}
	end

	properties (GetAccess = public, SetAccess = protected, Dependent)
		designMatrix(1,:)	ni.glm.dm.DesignMatrix {mustBeScalarOrEmpty}
	end

	properties (GetAccess = public, SetAccess = private, Dependent)
		structure(1,:)		ni.reference.dataset.Map
		surface(1,:)		ni.reference.surface.Surface
	end

	properties (GetAccess = public, SetAccess = private, Dependent)
		space
		beta
		resMS
		erdf
		dataset
	end

	properties (GetAccess = {?ni.results.internal.ResultsIo, ?ni.results.contrast.BaseContrast, ?ni.results.StatisticalMap, ?ni.results.internal.ContrastInfo}, SetAccess = private)
		g
		gSF
		xX
		xVi
		smoothness
		rpv
	end

	properties (Access = private, Dependent)
		betaDataset(1,:)	ni.dataset.Dataset
		resMSDataset(1,:)	ni.dataset.Dataset
	end

	properties (Access = private, Transient)
		prDataset(1,:)		ni.dataset.Dataset
	end

	properties (GetAccess = private, SetAccess = private)
		prDesignMatrix		ni.glm.dm.DesignMatrix
	end
	
	properties (Access = private)
		prBetaRef(1,:)		ni.reference.dataset.Dataset
		prResMSRef(1,:)		ni.reference.dataset.Dataset
		prParameterRef(1,:)	ni.reference.dataset.Dataset
		prProcDataRef(1,:)	ni.reference.dataset.Dataset
		prSurfaceRef(1,:)	ni.reference.surface.Surface
	end

	methods
		function this = ResultsIo (glm, dataset, g, gSF, beta, resMS, xX, xVi, smoothness, rpv)
			if isa(glm, 'ni.glm.Glm')
				this.glm = glm;
				this.prDesignMatrix = glm.designMatrix;
			else
				this.prDesignMatrix = glm;
			end
			this.prDataset = dataset;
			this.g = g;
			this.gSF = gSF;
			this.prBetaRef = getReference(beta);
			this.prResMSRef = getReference(resMS);
			this.xX = xX;
			this.xVi = xVi;
			this.smoothness = smoothness;
			this.rpv = rpv;
		end

		function dm = get.designMatrix (this)
			if ~isempty(this.prDesignMatrix)
				dm = this.prDesignMatrix;
			elseif ~isempty(this.glm)
				dm = this.glm.designMatrix;
			else
				error('No design matrix defined.');
			end
		end

		function set.designMatrix (this, dm)
			this.prDesignMatrix = dm;
		end
		
		function space = get.space (this)
			space = this.betaDataset.space;
		end

		function beta = get.beta (this)
			beta = value(this.betaDataset.data);
		end

		function resMS = get.resMS (this)
			resMS = value(this.resMSDataset.data);
		end

		function erdf = get.erdf (this)
			erdf = this.xX.erdf;
		end

		function dataset = get.dataset (this)
			if isempty(this.prDataset)
				if isempty(this.prProcDataRef)
					this.prDataset = reloadData(this.glm, this.betaDataset, this.g, this.gSF);
				else
					this.prDataset = getDataset(this.prProcDataRef.dataset);
				end
				addSurface(this.prDataset, this.prSurfaceRef);
			end
			dataset = this.prDataset;
		end

		function beta = get.betaDataset (this)
			try
				beta = getDataset(this.prBetaRef);
			catch err
				fileName = fullfile(this.directory, this.fileName + "_stat-beta_boldmap.dscalar.nii");
				if isfile(fileName)
					beta = ni.load.dataset(fileName);
					beta.surfaceSet = this.prBetaRef.surfaceSet;
					this.prBetaRef = getReference(beta);
				else
					rethrow(err);
				end
			end
		end

		function resMS = get.resMSDataset (this)
			try
				resMS = getDataset(this.prResMSRef);
			catch err
				fileName = fullfile(this.directory, this.fileName + "_stat-resms_boldmap.dscalar.nii");
				if isfile(fileName)
					resMS = ni.load.dataset(fileName);
					resMS.surfaceSet = this.prResMSRef.surfaceSet;
					this.prResMSRef = getReference(resMS);
				else
					rethrow(err);
				end
			end
		end

		function structure = get.structure (this)
			if isempty(this.glm)
				structure = ni.reference.dataset.Map.empty;
			else
				structure = this.glm.structure;
			end
		end

		function surface = get.surface (this)
			surface = this.prBetaRef.surfaceSet.surface;
		end
	end

	methods (Access = public, Sealed)
		function addSurface (this, arg)
			arguments
				this(1,1)	ni.results.internal.ResultsIo
			end

			arguments (Repeating)
				arg
			end

			if nargin == 1 && isa(arg{1}, 'ni.reference.surface.Surface')
				S = arg{1};
			else
				S = ni.reference.surface.Surface(arg{:});
			end

			addSurface(this.glm.data, S);
			addSurface(this.glm.structure, S);
			addSurface(this.prBetaRef, S);
			addSurface(this.prProcDataRef, S);
			if ~isempty(this.prDataset)
				addSurface(this.prDataset, S);
			end
		end

		function save (this, resultsDir, resultsFileName, arg)
			arguments
				this(1,1)				ni.results.Results
				resultsDir(1,1)			string = string(missing)
				resultsFileName(1,1)	string = string(missing)
				arg.data(1,1)			logical = false
				arg.structure(1,1)		logical = false
				arg.surface(1,1)		logical = false
			end

			if isempty(this.glm)
				return;
			end

			if ismissing(resultsDir)
				if ismissing(resultsFileName)
					if ismissing(this.directory) || ismissing(this.fileName)
						error("Specify the output directory and file name.");
					end
				else
					error("Specify the output directory.");
				end
			else
				if ~ismissing(resultsFileName)
					resultsDir = fullfile(resultsDir, resultsFileName);
				end
				[resultsDir, resultsFileName] = fileparts(resultsDir);
				if endsWith(resultsFileName, ".dscalar")
					resultsFileName = extractBefore(resultsFileName, ".dscalar");
				end
				if endsWith(resultsFileName, "_glm")
					resultsFileName = extractBefore(resultsFileName, "_glm");
				end
				this.directory = resultsDir;
				this.fileName = resultsFileName;
			end

			this.directory = io.abspath(this.directory);
			io.mkdir(this.directory);

			% Update references
			useAbsolutePaths(this.glm.data);
			useAbsolutePaths(this.glm.structure);
			setReferencePath(this.glm.data, this.directory);
			setReferencePath(this.glm.structure, this.directory);
			setReferencePath(this.prBetaRef, this.directory);
			setReferencePath(this.prResMSRef, this.directory);

			% Save dataset
			if arg.data
				saveDataset(this);
			else
				this.prProcDataRef(:) = [];
			end

			% Save structural images
			if arg.structure
				saveStructures(this);
			end

			% Save surface(s)
			if arg.surface
				saveSurfaces(this);
			end

			% Save parameter dataset
			saveParameters(this);

			% Save results object
			saveResults(this);
		end
	end

	methods (Access = protected)
		function this = onGetResults (this)
		end

		function ref = onGetReference (this)
			ref = ni.reference.results.Results.empty;
			for i=1:numel(this)
				ref(i) = ni.reference.results.Results(this(i));
			end
			ref = reshape(ref, size(this));
		end
	end

	methods (Static, Access = public)
		function this = load (resultsDir, fileName)
			arguments
				resultsDir(1,1)	string
				fileName(1,1)	string = string(missing)
			end

			if ~ismissing(fileName)
				resultsDir = fullfile(resultsDir, fileName);
			end
			resultsDir = io.abspath(resultsDir);
			[directory, fileName] = fileparts(resultsDir);
			if endsWith(fileName, ".dscalar")
				fileName = extractBefore(fileName, ".dscalar");
			end
			if endsWith(fileName, "_glm")
				fileName = extractBefore(fileName, "_glm");
			end

			% Load results
			this = ni.results.internal.ResultsIo.loadResults(directory, fileName);
			this.directory = directory;
			this.fileName  = fileName;

			% Set reference paths
			if ~isempty(this.glm)
				setReferencePath(this.glm.data, this.directory);
				setReferencePath(this.glm.structure, this.directory);
			end
			setReferencePath(this.prBetaRef, this.directory);
			setReferencePath(this.prResMSRef, this.directory);
			setReferencePath(this.prProcDataRef, this.directory);
			setReferencePath(this.prSurfaceRef, this.directory);

			% Convert old format
			if ~isempty(this.prParameterRef)
				convertParameters(this);
			end
		end
	end

	methods (Access = private, Static)
		function results = loadResults (directory, fileName)
			pname = fullfile(directory, fileName + "_glm.mat");
			if ~isfile(pname)
				error("GLM results file not found: %s.", pname);
			end
			load(pname, 'results');
			if ~isscalar(results) || ~isa(results, 'ni.results.Results')
				error("GLM results file does not contain a valid results object.");
			end
		end
	end

	methods (Access = private)
		function saveResults (results)
			tmpName = tempname + ".mat";
			save(tmpName, 'results');
			movefile(tmpName, fullfile(results.directory, results.fileName + "_glm.mat"));
		end

		function saveParameters (this)
			dname = this.fileName + "_stat-beta_boldmap.dscalar.nii";
			save(this.betaDataset, fullfile(this.directory, dname));
			this.prBetaRef = getReference(this.betaDataset);
			setRelativePath(this.prBetaRef.file, dname);
			setReferencePath(this.prBetaRef, this.directory);

			dname = this.fileName + "_stat-resms_boldmap.dscalar.nii";
			save(this.resMSDataset, fullfile(this.directory, dname));
			this.prResMSRef = getReference(this.resMSDataset);
			setRelativePath(this.prResMSRef.file, dname);
			setReferencePath(this.prResMSRef, this.directory);

			if ~isempty(this.prParameterRef)
				try
					delete(this.prParameterRef.file.fullName);
				catch
				end
				this.prParameterRef(:) = [];
			end
		end

		function saveDataset (this)
			D = this.dataset;
			if isTimeSeries(D)
				dname = this.fileName + "_data.dtseries.nii";
			else
				dname = this.fileName + "_data.dscalar.nii";
			end
			save(D, fullfile(this.directory, dname));
			this.prProcDataRef = getReference(D);
			setRelativePath(this.prProcDataRef.file, dname);
			setReferencePath(this.prProcDataRef, this.directory);
		end

		function saveStructures (this)
			for i=1:length(this.glm.structure)
				dname = this.fileName + "_anat" + i + ".dscalar.nii";
				D = getDataset(this.glm.structure(i));
				save(D, fullfile(this.directory, dname));
				D = getReference(D);
				setRelativePath(D.file, dname);
				setReferencePath(D, this.directory);
				this.glm.structure(i) = D;
			end
		end

		function saveSurfaces (this)
			this.prSurfaceRef = this.betaDataset.surfaceSet.surface;
			if ~isempty(this.prSurfaceRef)
				for i=1:length(this.prSurfaceRef)
					dname = this.fileName + "_surf" + i + ".surf.gii";
					S = getSurface(this.prSurfaceRef(i));
					save(S, fullfile(this.directory, dname));
					S = getReference(S);
					setRelativePath(S, dname);
					setReferencePath(S, this.directory);
					this.prSurfaceRef(i) = S;
				end
				this.betaDataset.surfaceSet.surface = this.prSurfaceRef;
				if ~isempty(this.prDataset)
					this.prDataset.surfaceSet.surface = this.prSurfaceRef;
				end
			end
		end

		function convertParameters (this)
			fileName = fullfile(this.directory, this.fileName + "_glm.dscalar.nii");
			if isfile(fileName)
				parameter = ni.load.dataset(fileName);
				parameter.surfaceSet = this.prParameterRef.surfaceSet;
			end

			this.prBetaRef = getReference(extract(parameter, 'Rows', 1:parameter.rows.dim-1));
			this.prResMSRef = getReference(extract(parameter, 'Rows', parameter.rows.dim));
		end
	end

	methods (Access = public, Sealed)
		function SPM = toSPM (this, arg)
			arguments
				this(1,1)					ni.results.internal.ResultsIo
				arg.splitHemispheres(1,1)	logical = false
				arg.subject(1,1)			string = string(missing)
			end

			SPM = toSPM(this.glm, 'designOnly', true, 'subject', arg.subject);
			fn = fieldnames(this.xX);
			for i=1:length(fn)
				SPM.xX.(fn{i}) = this.xX.(fn{i});
			end
			SPM.xVi = this.xVi;

			%-Map files
			SPM.xY.VY = ni.spm12.vol.open(this.dataset, 'splitHemispheres', arg.splitHemispheres);
			SPM.Vbeta = ni.spm12.vol.open(this.betaDataset, 'splitHemispheres', arg.splitHemispheres);
			SPM.VResMS = ni.spm12.vol.open(this.resMSDataset, 'splitHemispheres', arg.splitHemispheres);
			VRpv = ni.spm12.vol.open(ni.dataset.Dataset(ni.types.dimensions.Maps("RPV"), this.betaDataset.space, this.rpv));
			SPM.VM = ni.spm12.vol.open(ni.dataset.Dataset(ni.types.dimensions.Maps("mask"), this.betaDataset.space, uint8(this.betaDataset.mask)));

			%-Place global variates in xGX
			SPM.xGX.rg      = cat(1, this.g{:});
			SPM.xGX.gSF     = cat(1, this.gSF{:});

			%-Masking threshold
			if ~isfield(SPM.xM, 'TH')
				SPM.xM.TH = SPM.xGX.rg .* SPM.xGX.gSF * SPM.xM.gMT;
			end
			
			%-Contrasts
			C = this.contrast;
			for i=1:length(C)
				SPM.xCon(i) = spm_FcUtil('Set', ...
					char(C(i).name), ...
					char(C(i).type), ...
					'c', C(i).coefficient', ...
					SPM.xX.xKXs);
				X1o					= spm_FcUtil('X1o', SPM.xCon(i), this.xX.xKXs);
				[trMV, trMVMV]		= spm_SpUtil('trMV', X1o, this.xX.V);
				SPM.xCon(i).eidf	= trMV^2 / trMVMV;
				SPM.xCon(i).Vcon	= ni.spm12.vol.open(C(i).amplitude, 'splitHemispheres', arg.splitHemispheres);
				SPM.xCon(i).Vspm	= ni.spm12.vol.open(C(i).stats, 'splitHemispheres', arg.splitHemispheres);
			end

			if ismissing(this.directory)
				SPM.swd = pwd;
			else
				SPM.swd = char(io.abspath(this.directory));
			end
			SPM.xX.nKX = spm_DesMtx('sca', SPM.xX.xKXs.X, SPM.xX.name);

			SPM = repmat(SPM, 1, size(SPM.xY.VY,2));
			for i=1:length(SPM)
				SPM(i).xY.VY = SPM(i).xY.VY(:,i);
				SPM(i).Vbeta = SPM(i).Vbeta(i,:);
				SPM(i).VResMS = SPM(i).VResMS(i);
				SPM(i).VM = SPM(i).VM(i);
				for j=1:length(SPM(i).xCon)
					SPM(i).xCon(j).Vcon = SPM(i).xCon(j).Vcon(i);
					SPM(i).xCon(j).Vspm = SPM(i).xCon(j).Vspm(i);
				end

				if isVolume(SPM(i).xY.VY(1))
					[x,y,z] = ind2sub(SPM(i).xY.VY(1).dim, find(spm_read_vols(SPM(i).VM) == 1));
					SPM(i).xVol.XYZ = [x,y,z]';
					SPM(i).xVol.M = SPM(i).xY.VY(1).mat;
					SPM(i).xVol.iM = inv(SPM(i).xVol.M);
					SPM(i).xVol.DIM = SPM(i).xY.VY(1).dim';
					SPM(i).xVol.FWHM = this.smoothness.FWHMvol;
					SPM(i).xVol.R = this.smoothness.Rvol;
					SPM(i).xVol.S = size(SPM(i).xVol.XYZ,2);
				else
					SPM(i).xVol.XYZ = find(spm_read_vols(SPM(i).VM) == 1)';
					SPM(i).xVol.XYZ(2:3,:) = 1;
					SPM(i).xVol.M = eye(4);
					SPM(i).xVol.iM = eye(4);
					SPM(i).xVol.DIM = SPM(i).xY.VY(1).dim';
					SPM(i).xVol.FWHM = this.smoothness.FWHMsrf;
					SPM(i).xVol.R = this.smoothness.Rsrf;
					SPM(i).xVol.S = size(SPM(i).xVol.XYZ,2);
					SPM(i).xVol.G = SPM(i).xY.VY(1).private.private.metadata.value;
					if ~ismissing(arg.subject)
						SPM(i).designinfo.topology = 'conte69_32k';
					end
				end
				SPM(i).xVol.VRpv = VRpv(i);
			end
		end
	end
end

function useAbsolutePaths (dataset)
	% Relative paths would be lost when the reference path changes. Those with a
	% tag of io.dirtags are already absolute, and the tag must be kept
	for i=1:numel(dataset)
		surface = dataset(i).surfaceSet.surface;
		file = [dataset(i).file, surface.file];
		for j=find(isfile(file) & ~startsWith(string([file.absolutePath]), "${"))
			setAbsolutePath(file(j), file(j).fullName);
		end
	end
end
