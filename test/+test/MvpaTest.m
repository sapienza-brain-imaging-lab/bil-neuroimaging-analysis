classdef MvpaTest < matlab.unittest.TestCase
	%MVPATEST Compare RDMs and RSA with formulas written in another way

	properties
		data			% Observations by elements: 3 labels, 4 folds
		labels
		folds
		noise			% One matrix of residuals per fold
		patterns
	end

	methods (TestMethodSetup)
		function prepare (this)
			rng(1);
			space = brainModel(ni.space.volume.Volume([4 3 2]));
			mask = false(2, 24);
			mask(1,1:10) = true;
			mask(2,8:24) = true;
			parcels = ni.types.dimensions.Parcels(ni.types.structures.Parcel(["r1", "r2"]));
			this.patterns = ni.mvpa.Patterns("regional", space, parcels, mask);
			this.labels = repmat(["a"; "b"; "c"], 4, 1);
			this.folds = repelem((1:4)', 3);
			this.data = repmat(randn(3, 24), 4, 1) + 0.5 * randn(12, 24);
			this.noise = arrayfun(@(~)randn(60, 24), 1:4, UniformOutput=false);
		end
	end

	methods (Test)
		function euclidean (this)
			% Squared distances of the mean patterns
			M = ni.mvpa.MvpaDataset(this.data, labels=this.labels);
			X = squeeze(mean(reshape(this.data', 24, 3, 4), 3))';
			D = values(rdm(M, this.patterns, distance="euclidean", removeMean=false));
			this.verifyEqual(D, expected(this, @(m)pdist(X(:,m)).^2), 'AbsTol', 1e-10);
			D = values(rdm(M, this.patterns, distance="correlation"));
			this.verifyEqual(D, expected(this, @(m)pdist(X(:,m), 'correlation')), 'AbsTol', 1e-10);
		end

		function mahalanobis (this)
			% Mean of the residuals removed, shrinkage to the diagonal
			residuals = cat(1, this.noise{:});
			M = ni.mvpa.MvpaDataset(this.data, labels=this.labels, residuals=residuals, df=200);
			X = squeeze(mean(reshape(this.data', 24, 3, 4), 3))';
			D = values(rdm(M, this.patterns, distance="mahalanobis", removeMean=false));
			this.verifyEqual(D, expected(this, @(m)distances(X(:,m), X(:,m), ...
				ni.stats.estimateCovariance(residuals(:,m), df=200))), 'RelTol', 1e-8);
		end

		function crossnobis (this)
			% Mean of all the pairs of folds, with the noise of both
			M = ni.mvpa.MvpaDataset(this.data, labels=this.labels, folds=this.folds, residuals=this.noise, df=50);
			D = values(rdm(M, this.patterns, distance="crossnobis", removeMean=false));
			this.verifyEqual(D, expected(this, @(m)crossnobisDistances(this, m, [50 50 50 50])), 'RelTol', 1e-8);
		end

		function residualDatasets (this)
			% Residuals as datasets are the same as matrices
			rows = ni.types.dimensions.Series(60);
			residuals = cellfun(@(x)ni.dataset.Dataset(rows, this.patterns.origSpace, x), this.noise);
			A = ni.mvpa.MvpaDataset(this.data, labels=this.labels, folds=this.folds, residuals=this.noise);
			B = ni.mvpa.MvpaDataset(this.data, labels=this.labels, folds=this.folds, residuals=residuals);
			this.verifyEqual(B.df, [59 59 59 59]);
			this.verifyEqual(values(rdm(B, this.patterns, distance="crossnobis")), values(rdm(A, this.patterns, distance="crossnobis")), 'RelTol', 1e-10);
		end

		function residualsOfUnequalFolds (this)
			% Each fold has its own degrees of freedom, summed when folds are joined
			this.noise{2} = this.noise{2}(1:40,:);
			M = ni.mvpa.MvpaDataset(this.data, labels=this.labels, folds=this.folds, residuals=this.noise);
			this.verifyEqual(M.df, [59 39 59 59]);
			D = values(rdm(M, this.patterns, distance="crossnobis", removeMean=false));
			this.verifyEqual(D, expected(this, @(m)crossnobisDistances(this, m, M.df)), 'RelTol', 1e-8);

			residuals = cat(1, this.noise{:});
			X = squeeze(mean(reshape(this.data', 24, 3, 4), 3))';
			D = values(rdm(M, this.patterns, distance="mahalanobis", removeMean=false));
			this.verifyEqual(D, expected(this, @(m)distances(X(:,m), X(:,m), ...
				ni.stats.estimateCovariance(residuals(:,m), df=216))), 'RelTol', 1e-8);
		end

		function residualsOfResults (this)
			% Two runs of white noise with different length: the covariance of
			% each run must match the noise, whatever the number of runs
			folder = this.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
			n = [120 60];
			for r=1:2
				file = fullfile(folder, sprintf('run%d_bold.nii', r));
				N = nifti;
				N.dat = file_array(file, [6 6 6 n(r)], 'FLOAT32-LE');
				N.mat = [2 0 0 -7; 0 2 0 -7; 0 0 2 -7; 0 0 0 1];
				N.mat_intent = 'MNI152';
				N.timing = struct('toffset', 0, 'tspace', 2);
				create(N);
				N.dat(:,:,:,:) = 1000 + 10 * randn([6 6 6 n(r)]);
				onset = (4:12:(2*n(r)-20))';
				trial = repmat(["a"; "b"], ceil(length(onset)/2), 1);
				trials = table(onset, 2*ones(size(onset)), trial(1:length(onset)), VariableNames=["onset","duration","trial_type"]);
				data(r) = ni.reference.dataset.TimeSeries(string(file), "run" + r, ...
					protocol=ni.glm.fmri.Protocol(ni.glm.fmri.TrialList(trials))); %#ok<AGROW>
			end
			R = estimate(glm(data, smoothing=0, serialCorrelation="none"));
			M = ni.mvpa.MvpaDataset(R);
			this.verifyEqual(sum(M.df), R.erdf, 'RelTol', 1e-10);
			for r=1:2
				C = ni.stats.estimateCovariance(double(M.residuals{r}(:,:)), df=M.df(r), method="diag");
				this.verifyEqual(trace(C) / sum(double(R.resMS(:))), 1, 'AbsTol', 0.05);
			end
		end

		function autofold (this)
			M = ni.mvpa.MvpaDataset(this.data, labels=this.labels, autofold=true);
			this.verifyEqual(M.numFolds, 4);
			this.verifyEqual(M.foldIndices, this.folds);
		end

		function rsa (this)
			M = ni.mvpa.MvpaDataset(this.data, labels=this.labels);
			D = rdm(M, this.patterns, distance="euclidean");
			Y = values(D);
			x = [1; 0; 3];
			B = [ones(3, 1), x] \ Y;
			this.verifyEqual(values(rsa(D, x)), B(2,:), 'AbsTol', 1e-10);

			% Options are used both here and in the model
			B = x \ Y;
			this.verifyEqual(values(rsa(D, x, centerPredictors=false, intercept=false)), B, 'AbsTol', 1e-10);
			model = ni.mvpa.RsaModel(x, centerPredictors=false, intercept=false);
			this.verifyEqual(values(rsa(D, model)), B, 'AbsTol', 1e-10);
		end

		function rsaSquareModel (this)
			M = ni.mvpa.MvpaDataset(this.data, labels=this.labels);
			D = rdm(M, this.patterns, distance="euclidean");
			model = [0 1 0; 1 0 3; 0 3 0];
			this.verifyEqual(values(rsa(D, model)), values(rsa(D, [1; 0; 3])), 'AbsTol', 1e-10);
		end
	end

	methods (Access = private)
		function D = expected (this, fcn)
			D = zeros(3, 2);
			for i=1:2
				D(:,i) = fcn(this.patterns.mask(i,:));
			end
		end

		function d = crossnobisDistances (this, mask, df)
			d = zeros(1, 3);
			for f = nchoosek(1:4, 2)'
				C1 = ni.stats.estimateCovariance(this.noise{f(1)}(:,mask), df=df(f(1)));
				C2 = ni.stats.estimateCovariance(this.noise{f(2)}(:,mask), df=df(f(2)));
				d = d + distances(this.data(this.folds == f(1),mask), this.data(this.folds == f(2),mask), (C1 + C2) / 2) / 6;
			end
		end
	end
end

function X = values (D)
	X = double(value(D.data));
end

function d = distances (X, Y, covariance)
	pair = [2 1; 3 1; 3 2];
	d = zeros(1, 3);
	for i=1:3
		d(i) = (X(pair(i,1),:) - X(pair(i,2),:)) / covariance * (Y(pair(i,1),:) - Y(pair(i,2),:))';
	end
end
