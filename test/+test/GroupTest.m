classdef GroupTest < matlab.unittest.TestCase
	%GROUPTEST Compare the group analyses of the toolbox and of SPM
	%
	%  SPM builds its own design and covariance components
	%  (spm_run_factorial_design) and estimates them (spm_spm).
	%
	%    addpath('.../bil-neuroimaging-analysis/test')
	%    runtests('test.GroupTest')

	properties (Constant)
		tolerance = 1e-4	% SPM writes its images in single precision
		dims = [12 11 10]
	end

	properties
		folder
	end

	methods (TestMethodSetup)
		function prepare (this)
			this.folder = string(this.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture).Folder);
			this.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(spm('Dir'), 'matlabbatch')));
			this.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(spm('Dir'), 'config')));
			spm('defaults', 'fmri');
			spm_get_defaults('cmdline', true);
			rng(1);
		end
	end

	methods (Test)
		function testOneSample (this)
			[data, file] = createImages(this, 9, 1);
			R = estimateGlm(ni.glm.basic.OneSampleTTest("a"), data);
			SPM = estimateSpm(this, struct('t1', struct('scans', {cellstr(file)})));
			compare(this, R, SPM, "T", 1);
		end

		function testAnova (this)
			% Different subjects in each condition
			[data, file] = createImages(this, 9, 3);
			data = {data(:,1), data(1:7,2), data(1:8,3)};
			file = {file(:,1), file(1:7,2), file(1:8,3)};
			R = estimateGlm(ni.glm.basic.Anova(["a" "b" "c"], ["a - b" "a; b"]), data);
			cell = cellfun(@(x)struct('scans', {cellstr(x)}), file);
			SPM = estimateSpm(this, struct('anova', struct('icell', cell, 'dept', 0, 'variance', 0, 'gmsca', 0, 'ancova', 0)));
			compare(this, R, SPM, "T", [1 -1 0]);
			compare(this, R, SPM, "F", [1 0 0; 0 1 0]);
		end

		function testRepeatedMeasures (this)
			% Correlated conditions, with different variances
			[data, file] = createImages(this, 12, 3);
			R = estimateGlm(ni.glm.basic.Anova(["a" "b" "c"], ["a - b" "a; b; c"], repeatedMeasures=true), data);
			SPM = estimateSpm(this, struct('fd', factorial({file(:,1), file(:,2), file(:,3)})));
			compare(this, R, SPM, "T", [1 -1 0]);
			compare(this, R, SPM, "F", eye(3));
		end

		function testGroups (this)
			% Repeated measures in two groups of subjects
			[data, file] = createImages(this, 15, 3);
			group = [ones(1, 8), 2 * ones(1, 7)];
			for i=2:-1:1
				for j=3:-1:1
					maps{i,j} = data(group == i,j);
					files{i,j} = file(group == i,j);
				end
			end
			weight = kron(eye(3), [-1 1]);
			C = ni.glm.contrast.Contrast("group", "F", ["xa" "ya" "xb" "yb" "xc" "yc"], weight);
			R = estimateGlm(ni.glm.basic.Anova(C.predictor, C, repeatedMeasures=true), maps);
			SPM = estimateSpm(this, struct('fd', factorial(files)));
			compare(this, R, SPM, "F", weight(:,[1 3 5 2 4 6]), weight);	% The first factor of SPM is the group
		end

		function testMovedStructure (this)
			% The background of the results can be moved, if its folder has a tag
			tag = "ANALYSIS_TOOLBOX_TEST";
			this.addTeardown(@() io.dirtags.remove(tag));
			[data, file] = createImages(this, 9, 1);
			mkdir("atlas");
			copyfile(file(1), "atlas/brain.nii");
			writelines(["<ImageCollection name=""Test"" subject=""Test"" dataSpace=""Mni152"">"
				"	<Map name=""Brain"" hasVolumes=""yes"" hasSurfaces=""no"">"
				"		<File>brain.nii</File>"
				"	</Map>"
				"</ImageCollection>"], "atlas/test.collection.xml");
			io.dirtags.set(tag, fullfile(this.folder, "atlas"));
			C = ni.load.collection("${" + tag + "}/test.collection.xml");
			glm = ni.glm.basic.OneSampleTTest("a");
			glm.options.smoothing = 0;
			glm.data = data;
			glm.structure = C.volume;
			save(estimate(glm), fullfile(this.folder, "results", "test_glm.mat"));

			movefile("atlas", "moved");
			io.dirtags.set(tag, fullfile(this.folder, "moved"));
			R = ni.load.results(fullfile(this.folder, "results", "test_glm.mat"));
			this.verifyNotEmpty(getDataset(R.structure));
		end

		function testCovariance (this)
			% The covariance saved with a contrast is enough to compute its F
			data = createImages(this, 15, 3);
			R = estimateGlm(ni.glm.basic.Anova(["a" "b" "c"], "a; b; c", repeatedMeasures=true), data);
			C = R.contrast(end);
			save(C, "map_stat-F_boldmap", "stats", json=true, thresholded=false);
			info = io.jsondecode("map_stat-F_boldmap.json");

			value = arrayfun(@(x)double(x.data(1,:)), arrayfun(@getDataset, data), UniformOutput=false);
			value = reshape(cat(1, value{:}), 15, 3, []);
			[F, ~, df] = ni.stats.repeatedAnova(value, info.Covariance);
			map = ni.load.dataset("map_stat-F_boldmap.dscalar.nii");
			this.verifyEqual(F, double(map.data(1,:)), 'RelTol', this.tolerance);
			this.verifyEqual(df, info.DegreesOfFreedom(:)', 'RelTol', this.tolerance);
		end
	end

	methods (Access = private)
		function [data, file] = createImages (this, numSubjects, numConditions)
			% Smooth noise, correlated within subjects, and an effect in
			% some voxels
			effect = 2 * (rand(prod(this.dims), 1) > 0.7);
			for i=numSubjects:-1:1
				subject = noise(this);
				for j=numConditions:-1:1
					Y = 100 + effect / j + j * (subject + noise(this));
					N = nifti;
					N.dat = file_array(char(fullfile(this.folder, sprintf("s%02d_c%d.nii", i, j))), this.dims, 'FLOAT32-LE', 0, 1, 0);
					N.mat = [2 0 0 -14; 0 2 0 -12; 0 0 2 -10; 0 0 0 1];
					N.mat_intent = 'MNI152';
					create(N);
					N.dat(:,:,:) = reshape(Y - 100, this.dims);
					file(i,j) = string(N.dat.fname);
					data(i,j) = ni.reference.dataset.Map(file(i,j));
				end
			end
		end

		function e = noise (this)
			e = zeros(this.dims);
			spm_smooth(randn(this.dims), e, [2 2 2]);
			e = e(:) / std(e(:));
		end

		function SPM = estimateSpm (this, design)
			job.dir = cellstr(this.folder);
			job.des = design;
			job.cov = struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {});
			job.multi_cov = struct('files', {}, 'iCFI', {}, 'iCC', {});
			job.masking = struct('tm', struct('tm_none', 1), 'im', 1, 'em', {{''}});
			job.globalc.g_omit = 1;
			job.globalm = struct('gmsca', struct('gmsca_no', 1), 'glonorm', 1);
			spm_run_factorial_design(job);
			SPM = load(fullfile(this.folder, "SPM.mat")).SPM;
			SPM.swd = char(this.folder);
			SPM = spm_spm(SPM);
		end

		function compare (this, R, SPM, type, spmWeight, weight)
			% The contrast of the toolbox with the same weights
			if nargin < 6
				weight = spmWeight;
			end
			C = R.contrast;
			C = C(arrayfun(@(x)x.type == type && isequal(x.coefficient, weight), C));
			this.assertNotEmpty(C, 'Contrast');
			tol = {'RelTol', this.tolerance, 'AbsTol', this.tolerance};

			SPM.xCon = [SPM.xCon, spm_FcUtil('Set', 'x', char(type), 'c', spmWeight', SPM.xX.xKXs)];
			SPM = spm_contrasts(SPM, length(SPM.xCon));
			mask = spm_data_read(SPM.VM) > 0;
			value = spm_data_read(SPM.xCon(end).Vspm);
			C(1).stats.threshold = ni.results.Threshold(1, 'Unc', 1, 'Unc');
			this.verifyEqual(double(dataset(C(1).stats).data(1,:)), value(mask)', tol{:}, 'Statistics');
			this.verifyEqual(C(1).df, [SPM.xCon(end).eidf, SPM.xX.erdf], tol{:}, 'Degrees of freedom');
		end
	end
end

function R = estimateGlm (glm, data)
	glm.options.smoothing = 0;
	glm.options.maskZeros = 0;
	glm.data = data;
	R = estimate(glm);
end

function design = factorial (file)
	% One cell for each group (row) and repeated measure (column)
	factor = struct('name', {'group', 'measure'}, 'levels', num2cell(size(file)), ...
		'dept', {0, 1}, 'variance', {0, 1}, 'gmsca', 0, 'ancova', 0);
	[group, measure] = ndgrid(1:size(file, 1), 1:size(file, 2));
	level = [group(:), measure(:)];
	if size(file, 1) == 1
		factor(1) = [];
		level(:,1) = [];
	end
	for i=numel(file):-1:1
		cell(i) = struct('levels', level(i,:), 'scans', {cellstr(file{i})});
	end
	design = struct('fact', factor, 'icell', cell, 'contrasts', 0);
end
