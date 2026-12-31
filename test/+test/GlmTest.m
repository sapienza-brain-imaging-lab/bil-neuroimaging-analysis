classdef GlmTest < matlab.unittest.TestCase
	%GLMTEST Compare the GLMs estimated by the toolbox and by SPM
	%
	%  Both start from the same time series, onsets, durations, parameters and
	%  confounds. SPM builds its own design, filter, scaling and mask, and
	%  estimates the GLM with its own functions (spm_fmri_spm_ui, spm_spm,
	%  spm_contrasts).
	%
	%    addpath('.../bil-neuroimaging-analysis/test')
	%    runtests('test.GlmTest')
	%
	%  testRealData needs a real GLM, which is not part of the toolbox. It is
	%  estimated again with the same options, and nothing is saved near it:
	%
	%    setenv('NI_TEST_GLM', '.../sub-X_task-Y_space-fsLR_glm.mat')

	properties (TestParameter)
		serialCorrelation = {'none', 'AR(1)', 'FAST'}
		globalScaling = struct('session', false, 'scan', true)
		basisFunction = struct( ...
			'single',		ni.glm.bf.CanonicalHRF, ...
			'time',			ni.glm.bf.CanonicalHRF(true), ...
			'dispersion',	ni.glm.bf.CanonicalHRF(true, true), ...
			'fourier',		ni.glm.bf.FourierSet(20, 2), ...
			'hanning',		ni.glm.bf.HanningFourierSet(20, 2), ...
			'gamma',		ni.glm.bf.GammaFunctions, ...
			'fir',			ni.glm.bf.FiniteImpulseResponse)
	end

	properties (Constant)
		repetitionTime = 2
		numScans = [150 130]
		startScans = [0 3]		% Initial scans to be discarded
		tolerance = 1e-4		% SPM writes its images in single precision
	end

	properties
		folder
		session
	end

	methods (TestMethodSetup)
		function prepare (this)
			this.folder = string(this.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture).Folder);
			this.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(spm('Dir'), 'matlabbatch')));
			spm('defaults', 'fmri');
			spm_get_defaults('cmdline', true);
			rng(1);
			this.session = [createSession(this, 1), createSession(this, 2)];
		end
	end

	methods (Test)
		function testVolume (this, serialCorrelation, globalScaling)
			data = createVolumes(this);
			G = createGlm(this, data, smoothing=0, serialCorrelation=serialCorrelation, globalScaling=globalScaling);
			SPM = estimateSpm(this, G, [data.file], 0.8);
			R = estimate(G);

			I = compareGlm(this, R, SPM);
			compareContrasts(this, R, SPM);
			this.verifyEqual(I.smoothness.FWHMvol, SPM.xVol.FWHM, 'RelTol', this.tolerance, 'FWHM');
			this.verifyEqual(I.smoothness.Rvol, SPM.xVol.R, 'RelTol', this.tolerance, 'AbsTol', this.tolerance, 'Resels');
			this.verifyEqual(I.smoothness.V2Rvol, 1 / prod(SPM.xVol.FWHM), 'RelTol', this.tolerance, 'Voxels to resels');
		end

		function testBasisFunctions (this, basisFunction)
			data = createVolumes(this);
			G = createGlm(this, data, basisFunction=basisFunction, smoothing=0);
			SPM = estimateSpm(this, G, [data.file], 0.8);
			R = estimate(G);
			compareGlm(this, R, SPM);
			compareContrasts(this, R, SPM);
		end

		function testTimeModulation (this)
			data = createVolumes(this);
			G = createGlm(this, data, smoothing=0);
			P = G.paradigm;
			for i=1:length(P.condition)
				P.condition(i).timeModulation = 1;
			end
			P = addContrast(P, "time", "aByTime - bByTime");
			G.paradigm = P;
			SPM = estimateSpm(this, G, [data.file], 0.8);
			R = estimate(G);
			this.verifyTrue(ismember("time", string([R.contrast.name])));
			compareGlm(this, R, SPM);
			compareContrasts(this, R, SPM);

			exported = toSPM(G);
			this.verifyEqual(exported.xX.X(:,spmColumns(exported)), R.designMatrix.X, 'AbsTol', 1e-10);
		end

		function testQuadraticModulation (this)
			data = createVolumes(this);
			G = createGlm(this, data, basisFunction=ni.glm.bf.CanonicalHRF(true), smoothing=0);
			P = G.paradigm;
			for i=1:length(P.condition)
				P.condition(i).timeModulation = 2;
				if ~isempty(P.condition(i).parameter)
					P.condition(i).parameter.order = 2;
				end
			end
			G.paradigm = P;
			this.verifyTrue(ismember("Scan 1 aByLoadPower2TimeDerivative", G.designMatrix.Xname));
			SPM = estimateSpm(this, G, [data.file], 0.8);
			R = estimate(G);
			compareGlm(this, R, SPM);
			compareContrasts(this, R, SPM);

			exported = toSPM(G);
			this.verifyEqual(exported.xX.X(:,spmColumns(exported)), G.designMatrix.X, 'AbsTol', 1e-10);
		end

		function testCentering (this)
			% Parameters are centered only if requested
			G = createGlm(this, createVolumes(this), smoothing=0);
			for center = [true, false]
				P = G.paradigm;
				P.options.orthogonalizeParameters = false;
				P.options.meanCenterParameters = center;
				G.paradigm = P;
				column = G.designMatrix.block(1).column;
				name = arrayfun(@(x)x.predictor.name, column);
				total = sum(column(name == "aByLoad").stimulus);
				this.verifyEqual(abs(total) < 1e-8, center);
			end
		end

		function testMultipleColumns (this)
			% The name of a predictor indicates all its columns
			G = createGlm(this, createVolumes(this), basisFunction=ni.glm.bf.CanonicalHRF(true), smoothing=0);
			P = G.paradigm;
			P.contrast = ni.glm.contrast.define('diff', 'a - b', 'first', 'aHrf', 'rows', 'a; b', 'all', 'a + b', ...
				'delay', 'aTimeDerivative - aHrf', 'both', 'diff & all');
			G.paradigm = P;
			C = G.designMatrix.contrast;
			this.verifyEqual(string([C.name]), ["diff" + ["", "Hrf", "TimeDerivative"], "first", "rows", ...
				"all" + ["", "Hrf", "TimeDerivative"], "delay", "both" + ["", "Hrf", "TimeDerivative"]]);
			this.verifyEqual(string([C.type]), ["F", "T", "T", "T", "F", "F", "T", "T", "T", "F", "T", "T"]);

			column = @(name)double(endsWith(G.designMatrix.Xname, " " + name)) / 2;	% Two runs
			hrf = column("aHrf") - column("bHrf");
			td = column("aTimeDerivative") - column("bTimeDerivative");
			this.verifyEqual(C(1).coefficient, [hrf; td]);
			this.verifyEqual(C(2).coefficient, hrf);
			this.verifyEqual(C(3).coefficient, td);
			this.verifyEqual(C(5).coefficient, [column("aHrf"); column("aTimeDerivative"); column("bHrf"); column("bTimeDerivative")]);

			for wrong = ["a - aByLoad", "aHrf - b"]
				P.contrast = ni.glm.contrast.define(wrong);
				G.paradigm = P;
				this.verifyError(@()G.designMatrix, 'ni:glm:contrast');
			end
			P.contrast = ni.glm.contrast.define("a - c");
			this.verifyEmpty(P.contrast);

			% Contrasts can be added to the results, and saved with them
			P.contrast = ni.glm.contrast.Contrast.empty;
			G.paradigm = P;
			R = estimate(G);
			C = getContrast(R, "a - b");
			this.verifyEqual(string(C.type), "F");
			save(R, fullfile(this.folder, "test_glm.mat"));
			S = ni.load.results(fullfile(this.folder, "test_glm.mat"));
			this.verifyEqual(string([S.contrast.name]), string([R.contrast.name]));
			this.verifyTrue(all(ismember("a-b" + ["", "Hrf", "TimeDerivative"], string([S.contrast.name]))));

			E = extract(R, ni.region.IndexList(1:5), "estimate");
			this.verifyEqual(E.Predictor', ["aHrf", "aTimeDerivative", "aByLoadHrf", "aByLoadTimeDerivative", "bHrf", "bTimeDerivative"]);
		end

		function testPercentSignalChange (this)
			% The percentage is of the mean signal, also when it is removed
			G = createGlm(this, createVolumes(this), smoothing=0);
			R = estimate(G);
			region = ni.region.Sphere;
			region.center = [-4 -2 -2];
			region.radius = 4;
			for run = 1:2
				block = G.designMatrix.block(run);
				columns = block.columnIndex(block.ofInterest);
				predictor = [block.column.predictor];
				constant = block.column([predictor.type] == ni.glm.predictor.PredictorType.ConstantTerm).columnIndex;
				baseline = extract(R, region, summaryFcn="mean", adjustMode="none").beta(constant);
				for mode = ["none", "beforeSummary"]
					E = extract(R, region, summaryFcn="mean", adjustMode=mode);
					expected = 100 * E.beta(columns) / baseline;
					E = extract(R, region, summaryFcn="mean", adjustMode=mode, percentSignalChange=true);
					this.verifyEqual(E.beta(columns), expected, 'RelTol', 1e-6, mode);
				end
				E = extract(R, region, summaryFcn="mean", adjustMode="afterSummary", percentSignalChange=true);
				this.verifyEqual(E.beta(columns), expected, 'RelTol', 1e-6, "afterSummary");
				E = extract(R, region, summaryFcn="eigen", percentSignalChange=true);
				this.verifyEqual(E.beta(columns), expected, 'AbsTol', 0.2, "eigen");
			end
		end

		function testSavedSpec (this, basisFunction)
			% What is saved is read back, or the GLM would always be computed again
			spec = ni.glm.fmri.FmriGlmSpec(basisFunction=basisFunction);
			this.verifyTrue(isequal(io.jsondecode(io.jsonencode(spec), 'ni.glm.fmri.FmriGlmSpec'), spec));

			C = [ni.glm.contrast.define("a - b"), ni.glm.contrast.define("a; b"), ni.glm.contrast.Contrast("c", "F", "a", [1; 2])];
			D = io.jsondecode(io.jsonencode(C), 'ni.glm.contrast.Contrast');
			this.verifyEqual({D.weight}, {C.weight});
		end

		function testConjunction (this)
			% A conjunction does not change the contrasts it is made of
			R = estimate(createGlm(this, createVolumes(this), smoothing=0));
			C = apply(ni.glm.contrast.define('c1', 'a', 'c2', 'a + b'), R);
			coefficient = C(2).coefficient;
			either = conjunction(C, "Or", name="either");
			this.verifyNotEqual(either.contrast(2).coefficient, coefficient);	% orthogonal to the first
			this.verifyEqual(C(2).coefficient, coefficient);
		end

		function testLoadSpm (this)
			% Results of SPM read by the toolbox
			data = createVolumes(this);
			SPM = estimateSpm(this, createGlm(this, data, smoothing=0), [data.file], 0.8);
			R = ni.spm12.results.load(this.folder);
			mask = spm_data_read(SPM.VM) > 0;
			for i=1:length(SPM.Vbeta)
				value = spm_data_read(SPM.Vbeta(i));
				this.verifyEqual(double(R.beta(i,:)), value(mask)', 'AbsTol', 1e-10);
			end
			value = spm_data_read(SPM.VResMS);
			this.verifyEqual(double(R.resMS), value(mask)', 'AbsTol', 1e-10);
		end

		function testLoadSpmContrasts (this, basisFunction)
			% The contrasts of SPM have the same statistics in the toolbox
			data = createVolumes(this);
			G = createGlm(this, data, basisFunction=basisFunction, smoothing=0);
			SPM = estimateSpm(this, G, [data.file], 0.8);

			% The last column of each condition, in both sessions
			column = @(s,name)SPM.xX.name == "Sn(" + s + ") " + name + "*bf(" + basisFunction.numColumns + ")";
			both = @(name)double(column(1, name) + column(2, name))';
			name = ["last", "mixed", "rows", "session", "last", "a"];
			type = ["T", "T", "F", "T", "T", "T"];
			c = {both("a") - both("b"), both("a") - both("axload^1"), [both("a"), 2 * both("b")], ...
				double(column(1, "a"))', both("b"), both("a")};
			SPM.xCon = [];
			for i=1:length(c)
				SPM.xCon = [SPM.xCon, spm_FcUtil('Set', char(name(i)), char(type(i)), 'c', c{i}, SPM.xX.xKXs)];
			end
			SPM = spm_contrasts(SPM);

			% The others can't be read: different weights, or repeated names
			R = ni.spm12.results.load(this.folder);
			[found, j] = ismember(string([R.contrast.name]), name(1:3));
			this.verifyEqual(j(found), 1:3);
			this.verifyFalse(ismember("session", string([R.contrast.name])));
			mask = spm_data_read(SPM.VM) > 0;
			for i=1:3
				C = findContrast(R, name(i));
				this.verifyEqual(C.coefficient, c{i}', 'AbsTol', 1e-10);
				C.stats.threshold = ni.results.Threshold(1, 'Unc', 1, 'Unc');
				value = spm_data_read(SPM.xCon(i).Vspm);
				this.verifyEqual(double(dataset(C.stats).data(1,:)), value(mask)', 'RelTol', this.tolerance, 'AbsTol', this.tolerance);
			end

			% Contrasts can still be added
			getContrast(R, "a - b");
			this.verifyTrue(all(ismember([name(1:3), "a-b"], string([R.contrast.name]))));
		end

		function testSurface (this, serialCorrelation)
			[x, y, z] = sphere(40);
			node = unique(round(50 * [x(:), y(:), z(:)], 6), 'rows');
			mesh = ni.space.surface.Mesh(node, convhull(node));
			mesh.brainStructure = ni.types.BrainStructure.CortexLeft;
			kernel = spm_mesh_smooth(struct('faces', double(mesh.triangle), 'vertices', node));

			data = ni.reference.dataset.TimeSeries.empty;
			fileName = strings(1, 2);
			for i=1:2
				s = this.session(i);
				Y = simulate(this, s, 1000 * ones(1, mesh.numNodes), @(e)spm_mesh_smooth(kernel, e', 20)');
				Y = Y(s.start+1:end,:);
				rows = ni.types.dimensions.Series;
				rows.numPoints = size(Y,1);
				rows.step = this.repetitionTime;
				prot = protocol(s.trials, s.confounds, s.start * this.repetitionTime, s.start);
				data(i) = ni.reference.dataset.TimeSeries(ni.dataset.Dataset(rows, brainModel(mesh), Y), "run" + i, protocol=prot);
				fileName(i) = fullfile(this.folder, "run" + i);
				writeSurfaces(Y, mesh, fileName(i));
			end

			G = createGlm(this, data, smoothing=0, serialCorrelation=serialCorrelation);
			SPM = estimateSpm(this, G, fileName, -Inf);
			R = estimate(G);

			I = compareGlm(this, R, SPM);
			compareContrasts(this, R, SPM);
			this.verifyEqual(I.smoothness.FWHMsrf, SPM.xVol.FWHM, 'RelTol', this.tolerance, 'FWHM');
			this.verifyEqual(I.smoothness.Rsrf, SPM.xVol.R, 'RelTol', this.tolerance, 'AbsTol', this.tolerance, 'Resels');
		end

		function testRealData (this)
			% All the grayordinates are given to SPM as nodes of one surface,
			% already smoothed, so that they share the serial correlation. The
			% smoothness is not compared, as that surface has no real shape.
			resultsFile = getenv('NI_TEST_GLM');
			this.assumeNotEmpty(resultsFile, 'NI_TEST_GLM has not been set.');
			G = ni.load.results(string(resultsFile)).glm;
			dm = G.designMatrix;
			this.assumeFalse(isVolumeGlm(G), 'This test needs surfaces.');
			this.assumeTrue(isscalar(G.data) || G.options.scanSpecificEffects, 'SPM has no effects shared by scans.');

			D = copy(getDataset(G.data), 'CopyData', true, 'DataType', datatype.Double);
			this.session = struct('trials', {}, 'confounds', {}, 'start', {});
			fileName = strings(size(D));
			row = 0;
			for i=1:length(D)
				% As the toolbox does before smoothing
				value = double(D(i).data(:,:));
				D(i).mask = D(i).mask & any(diff(value), 1) & all(value ~= 0, 1);
				S = smooth(D(i), G.options.smoothing, 'precomputedDistances', G.options.precomputedDistances);
				Y = double(S.data(:,:));
				Y(:, ~S.mask) = NaN;
				fileName(i) = fullfile(this.folder, "run" + i);
				writeSurfaces(Y, [], fileName(i));

				P = G.data(i).protocol;
				trials = table(P.onset, P.duration, P.trialType, 'VariableNames', {'onset', 'duration', 'trial_type'});
				trials = trials(ismember(trials.trial_type, string([G.paradigm.condition.name])),:);
				column = dm.block(i).column;
				column = column(arrayfun(@(c)~c.predictor.ofInterest && c.predictor.type ~= ni.glm.predictor.PredictorType.ConstantTerm, column));
				this.session(i) = struct('trials', trials, 'confounds', array2table([column.columnValue]), 'start', 0);
				row = row + size(Y,1);
			end
			this.assertEqual(row, dm.numRows);

			SPM = estimateSpm(this, G, fileName, -Inf);
			R = estimate(G);
			compareGlm(this, R, SPM);
			compareContrasts(this, R, SPM);
		end
	end

	methods (Access = private)
		function s = createSession (this, index)
			% Two conditions, one with events and one with blocks: the first has
			% a parameter
			n = this.numScans(index);
			onset = (12:14:(n*this.repetitionTime - 30))' + 3 * rand;
			type = repmat(["a"; "b"], ceil(length(onset)/2), 1);
			type = type(1:length(onset));
			duration = 8 * (type == "b");
			load = NaN(size(onset));
			load(type == "a") = randn(nnz(type == "a"), 1);
			s.trials = table(onset, duration, type, load, 'VariableNames', {'onset', 'duration', 'trial_type', 'load'});
			s.confounds = array2table(cumsum(randn(n, 3)) / 10, 'VariableNames', {'trans_x', 'trans_y', 'rot_z'});
			s.start = this.startScans(index);
		end

		function Y = simulate (this, s, baseline, smoothFcn)
			% Signal, slow drift, and smooth noise with serial correlation
			n = height(s.confounds);
			time = (0:n-1)' * this.repetitionTime;
			signal = zeros(n, 1);
			for i=1:height(s.trials)
				signal = signal + (time >= s.trials.onset(i) + 4 & time < s.trials.onset(i) + 10 + s.trials.duration(i)) ...
					* (1 + (s.trials.trial_type(i) == "b"));
			end
			nodes = length(baseline);
			noise = filter(1, [1 -0.4], smoothFcn(randn(n, nodes)));
			noise = noise ./ std(noise(:));
			effect = 4 * ((1:nodes) < nodes/2);
			Y = baseline .* (1 + (signal * effect + 10 * noise + 3 * sin(time/60) + s.confounds.trans_x) / 1000);
			Y = double(single(Y .* (1 + 0.002 * randn(n, 1))));
		end

		function data = createVolumes (this)
			% A bright ball in a dark background, read by both from a file
			dims = [14 13 12];
			[x, y, z] = ndgrid(1:dims(1), 1:dims(2), 1:dims(3));
			baseline = 50 + 950 * ((x-7).^2 + (y-7).^2 + (z-6).^2 < 28);
			for i=2:-1:1
				s = this.session(i);
				Y = simulate(this, s, baseline(:)', @(e)smoothNoise(e, dims));
				N = nifti;
				N.dat = file_array(char(fullfile(this.folder, "run" + i + "_bold.nii")), [dims, size(Y,1)], 'FLOAT32-LE', 0, 1, 0);
				N.mat = [2 0 0 -16; 0 2 0 -14; 0 0 2 -12; 0 0 0 1];
				N.mat_intent = 'MNI152';
				N.timing = struct('toffset', 0, 'tspace', this.repetitionTime);
				create(N);
				N.dat(:,:,:,:) = reshape(Y', [dims, size(Y,1)]);
				data(i) = ni.reference.dataset.TimeSeries(string(N.dat.fname), "run" + i, ...
					startFrames=s.start, protocol=protocol(s.trials, s.confounds, 0, 0));
			end
		end

		function G = createGlm (this, data, options)
			arguments
				this
				data
				options.?ni.glm.fmri.FmriGlmOptions
				options.basisFunction = ni.glm.bf.CanonicalHRF
			end
			options = namedargs2cell(options);
			G = glm(data, options{:}, includeParameters="load", ...
				includeConfounds=string(this.session(1).confounds.Properties.VariableNames), ...
				contrast=["a - b", "a; b"]);
		end

		function SPM = estimateSpm (this, G, fileName, maskThreshold)
			SPM = struct;
			SPM.xY.RT = G.data(1).repetitionTime;
			bf = G.paradigm.condition(1).basisFunction;
			SPM.xBF = struct('UNITS', 'secs', 'Volterra', 1, ...
				'T', G.options.microtimeResolution, 'T0', G.options.microtimeOnset);
			if isa(bf, 'ni.glm.bf.CanonicalHRF')
				names = {'hrf', 'hrf (with time derivative)', 'hrf (with time and dispersion derivatives)'};
				SPM.xBF.name = names{bf.numColumns};
			else
				names = struct('FourierSet', 'Fourier set', 'HanningFourierSet', 'Fourier set (Hanning)', ...
					'GammaFunctions', 'Gamma functions', 'FiniteImpulseResponse', 'Finite Impulse Response');
				SPM.xBF.name = names.(string(bf.type));
				SPM.xBF.length = bf.windowLength;
				SPM.xBF.order = bf.order;
			end
			scans = strings(0, 1);
			condition = string([G.paradigm.condition.name]);
			for i=1:length(this.session)
				s = this.session(i);
				if isa(fileName, 'string')
					file = dir(fileName(i) + "_*.gii");
					file = string(fullfile({file.folder}, {file.name}))';
				else
					file = string(fileName(i).fullName) + "," + ((s.start+1):height(s.confounds))';
				end
				SPM.nscan(i) = length(file);
				scans = [scans; file]; %#ok<AGROW>
				for j=1:length(condition)
					T = s.trials(s.trials.trial_type == condition(j),:);
					U = struct('name', {{char(condition(j))}}, 'ons', T.onset - s.start * SPM.xY.RT, 'dur', T.duration);
					U.P = struct('name', 'none', 'h', 0);
					if ismember('load', T.Properties.VariableNames) && all(isfinite(T.load))
						U.P = struct('name', 'load', 'P', T.load, 'h', G.paradigm.condition(j).parameter.order);
					end
					if G.paradigm.condition(j).timeModulation
						time = struct('name', 'time', 'P', U.ons / 60, 'h', G.paradigm.condition(j).timeModulation);
						if isfield(U.P, 'P')
							U.P = [time, orderfields(U.P, time)];
						else
							U.P = time;
						end
					end
					SPM.Sess(i).U(j) = U;
				end
				% The toolbox centers confounds: this only moves the constant
				C = s.confounds{s.start+1:end,:};
				SPM.Sess(i).C.C = C - mean(C, 1);
				SPM.Sess(i).C.name = s.confounds.Properties.VariableNames;
				SPM.xX.K(i).HParam = G.options.highPassFilter;
			end
			SPM.xY.P = char(scans);
			SPM.xVi.form = char(G.options.serialCorrelation);
			SPM.xM.gMT = maskThreshold;
			if G.options.globalScaling
				SPM.xGX.iGXcalc = 'Scaling';
			else
				SPM.xGX.iGXcalc = 'None';
			end

			SPM = spm_fmri_spm_ui(SPM);
			SPM = spm_spm(SPM);
		end

		function I = compareGlm (this, R, SPM)
			% Includes the properties that are not public
			this.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture('MATLAB:structOnObject'));
			I = struct(R);
			tol = {'RelTol', this.tolerance, 'AbsTol', this.tolerance};

			column = spmColumns(SPM);
			this.assertEqual(R.designMatrix.X, SPM.xX.X(:,column), 'AbsTol', 1e-10, 'Design matrix');
			this.verifyEqual(full(I.xVi.V), full(SPM.xVi.V), 'AbsTol', this.tolerance, 'Serial correlation');
			this.verifyEqual([I.xX.trRV, I.xX.erdf], [SPM.xX.trRV, SPM.xX.erdf], 'RelTol', this.tolerance, 'Degrees of freedom');

			% Mask, betas and residuals
			mask = spm_data_read(SPM.VM) > 0;
			this.assertEqual(getMask(R), find(mask(:)'), 'Mask');
			beta = zeros(length(column), nnz(mask));
			for i=1:length(column)
				value = spm_data_read(SPM.Vbeta(column(i)));
				beta(i,:) = value(mask);
			end
			this.verifyEqual(double(R.beta), beta, tol{:}, 'Betas');
			value = spm_data_read(SPM.VResMS);
			this.verifyEqual(double(R.resMS), value(mask)', 'RelTol', this.tolerance, 'Residuals');
		end

		function compareContrasts (this, R, SPM)
			column = spmColumns(SPM);
			mask = spm_data_read(SPM.VM) > 0;
			tol = {'RelTol', this.tolerance, 'AbsTol', this.tolerance};
			for C = R.contrast
				c = zeros(size(SPM.xX.X,2), size(C.coefficient,1));
				c(column,:) = C.coefficient';
				xCon = spm_FcUtil('Set', char(C.name), char(string(C.type)), 'c', c, SPM.xX.xKXs);
				SPM.xCon = [SPM.xCon, xCon];
				SPM = spm_contrasts(SPM, length(SPM.xCon));
				value = spm_data_read(SPM.xCon(end).Vspm);
				C.stats.threshold = ni.results.Threshold(1, 'Unc', 1, 'Unc');
				stats = double(dataset(C.stats).data(1,:));
				this.verifyEqual(stats, value(mask)', tol{:}, "Statistics of " + C.name);
				this.verifyEqual(C.df, [SPM.xCon(end).eidf, SPM.xX.erdf], 'RelTol', this.tolerance, "Degrees of freedom of " + C.name);
			end
		end
	end
end

function column = spmColumns (SPM)
	% The toolbox puts the conditions of all the scans first, then the
	% confounds and the constant of each scan
	column = [];
	confounds = [];
	for i=1:length(SPM.Sess)
		n = length(SPM.Sess(i).C.name);
		column = [column, SPM.Sess(i).col(1:end-n)]; %#ok<AGROW>
		confounds = [confounds, SPM.Sess(i).col(end-n+1:end), SPM.xX.iB(i)]; %#ok<AGROW>
	end
	column = [column, confounds];
end

function index = getMask (R)
	% Position of the voxels or nodes of the results in the original data
	original = getDataset(R.glm.data(1)).space.structure;
	last = cumsum([original.dim]);
	index = [];
	for s = R.space.structure
		i = find([original.brainStructure] == s.brainStructure);
		[~, j] = ismember(getNodes(s), getNodes(original(i)));
		index = [index, last(i) - original(i).dim + j]; %#ok<AGROW>
	end
end

function list = getNodes (structure)
	if isa(structure, 'ni.types.structures.VoxelSet')
		list = structure.voxelList(:)';
	else
		list = structure.nodeList(:)';
	end
end

function P = protocol (trials, confounds, startTime, startFrames)
	trials.onset = trials.onset - startTime;
	P = ni.glm.fmri.Protocol(ni.glm.fmri.TrialList(trials), [], confounds(startFrames+1:end,:));
end

function e = smoothNoise (e, dims)
	for i=1:size(e,1)
		out = zeros(dims);
		spm_smooth(reshape(e(i,:), dims), out, [3 3 3]);
		e(i,:) = out(:);
	end
end

function writeSurfaces (Y, mesh, fileName)
	% One file for each scan, linked to the surface
	surfaceFile = fileName + ".surf.gii";
	if isempty(mesh)
		n = size(Y,2);
		M = gifti(struct('faces', [1:n-2; 2:n-1; 3:n]', 'vertices', [(1:n)', mod((1:n)',2), zeros(n,1)]));
	else
		M = gifti(struct('faces', double(mesh.triangle), 'vertices', mesh.node));
	end
	save(M, char(surfaceFile), 'Base64Binary');
	for t=1:size(Y,1)
		g = gifti(struct('cdata', single(Y(t,:)')));
		g.private.metadata = struct('name', 'SurfaceID', 'value', char(surfaceFile));
		save(g, char(fileName + "_" + compose("%04d", t) + ".gii"), 'ExternalFileBinary');
	end
end
