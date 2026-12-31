classdef PebResults < ni.dcm.Results
	properties (GetAccess = public, SetAccess = immutable)
		options
	end

	properties (GetAccess = public, SetAccess = private, Dependent)
		subjects
		covariates
		parameters
	end

	properties (GetAccess = public, SetAccess = private, Hidden)
		PEB
		BMR
	end

	methods (Access = public, Static)
		function this = load (fileName)
			arguments
				fileName(1,1)		string
			end

			fileName = io.checkfile(fileName, Extension="mat", MustExist=true);
			try
				load(fileName, "model", "options", "GCM", "PEB", "BMA", "BMR");
			catch
				load(fileName, "model", "options", "PEB", "BMA", "BMR");
				GCM = [];
			end
			this = ni.dcm.PebResults(model, options, GCM, PEB, BMA, BMR);
		end
	end

	methods (Access = ?ni.dcm.Results)
		function this = PebResults (model, options, GCM, PEB, BMA, BMR)
			this = this@ni.dcm.Results(model);
			this.options = options;
			this.DCM = GCM;
			this.PEB = PEB;
			this.BMA = BMA;
			this.BMR = BMR;
		end
	end

	methods
		function sub = get.subjects (this)
			sub = string(this.BMA.Snames)';
		end

		function cov = get.covariates (this)
			cov = string(this.BMA.Xnames)';
		end

		function T = get.parameters (this)
			[T, index] = getTable(this.model);
			T = T(ismember(index, this.BMA.Pind),:);
		end

		function save (this, fileName)
			arguments
				this(1,1)		ni.dcm.PebResults
				fileName(1,1)	string {mustBeNonzeroLengthText}
			end

			model = this.model;
			options = this.options;
			GCM = this.DCM;
			PEB = this.PEB;
			BMA = this.BMA;
			BMR = this.BMR;

			fileName = io.checkfile(fileName, Extension="mat", CreateParent=true);
			save(fileName, "model", "options", "GCM", "PEB", "BMA", "BMR");
		end

		function M = matrices (this, threshold)
			arguments
				this(1,1)		ni.dcm.PebResults
				threshold(1,1)	double {mustBeNonnegative, mustBeLessThanOrEqual(threshold,1)} = 0
			end

			[R, I] = getPebBmcResults (this);
			n = length(this.model.region);
			c = length(this.model.condition);

			cv = length(this.covariates);
			M = repmat(struct, 1, cv);

			for i=1:cv
				M(i).covariate = this.covariates(i);
				M(i).A = fillMatrix([n,n], 1);
				M(i).B = fillMatrix([n,n,c], 2);
				M(i).C = fillMatrix([n,c], 3);
				M(i).D = fillMatrix([n,n,n], 4);
			end

			function M = fillMatrix (siz, ind)
				M.effectSize = NaN(siz);
				M.variance = M.effectSize;
				M.probability = M.effectSize;
				M.pvalue = M.effectSize;

				j = I.matrix == ind;
				M.effectSize(I.mindex(j)) = R.Ep(j,i);
				M.variance(I.mindex(j)) = R.Cp(j,i);
				M.probability(I.mindex(j)) = R.Pp(j,i);
				M.pvalue(I.mindex(j)) = R.pval(j,i);

				k = M.probability < threshold;
				M.effectSize(k) = -Inf;
				M.variance(k) = -Inf;
			end
		end

		function T = table (this)
			arguments
				this(1,1)		ni.dcm.PebResults
			end

			[R, I]			= getPebBmcResults(this);
			T				= getTable(this.model, I);
			T				= repmat(T, length(this.covariates), 1);
			T.Covariate		= reshape(repmat(this.covariates, size(R.Ep, 1), 1), [], 1);
			T.EffectSize	= R.Ep(:);
			T.Variance		= R.Cp(:);
			T.Probability	= R.Pp(:);
			T.PValue		= R.pval(:);
			T.Matrix		= [];
		end

		function disp (this)
			if isscalar(this)
				disp(table(this));
			else
				builtin('disp', this);
			end
		end

		function R = combine (this)
			arguments
				this(1,:)		ni.dcm.PebResults
			end

			assert(isscalar(unique([this.model])), 'The PEBs to be combined must derive from the same first-level model.');
			opt = [this.options];
			for i=2:length(this)
				assert(isequal(opt(i).model, opt(1).model), 'The PEBs to be combined must share the same second-level model.');
			end
			assert(length(unique([opt.fields])) == length(opt) && ~any([opt.fields] == "all"), 'The Pebs to be combined must refer to different DCM matrices.');
			[~,j] = sort([opt.fields]);
			this = this(j);
			opt = opt(1);
			opt.fields = "all";

			R = ni.dcm.PebResults(this(1).model, opt, this(1).DCM, this(1).PEB, this(1).BMA, this(1).BMR);
			for i=2:length(this)
				R.PEB.Pnames = [R.PEB.Pnames; this(i).PEB.Pnames];
				R.PEB.Pind = [R.PEB.Pind; this(i).PEB.Pind];
				R.PEB.Pind0 = [R.PEB.Pind0; this(i).PEB.Pind0];
				R.PEB.M.W = blkdiag(R.PEB.M.W, this(i).PEB.M.W);
				R.PEB.M.U = blkdiag(R.PEB.M.U, this(i).PEB.M.U);
				R.PEB.M.pE = [R.PEB.M.pE; this(i).PEB.M.pE];
				R.PEB.M.pC = blkdiag(R.PEB.M.pC, this(i).PEB.M.pC);
				R.PEB.M.hE = [R.PEB.M.hE; this(i).PEB.M.hE];
				R.PEB.M.hC = blkdiag(R.PEB.M.hC, this(i).PEB.M.hC);
				R.PEB.M.Q = [R.PEB.M.Q, this(i).PEB.M.Q];
				R.PEB.Ep = [R.PEB.Ep; this(i).PEB.Ep];
				R.PEB.Eh = [R.PEB.Eh; this(i).PEB.Eh];
				R.PEB.Ch = blkdiag(R.PEB.Ch, this(i).PEB.Ch);
				R.PEB.Cp = blkdiag(R.PEB.Cp, this(i).PEB.Cp);
				R.PEB.Ce = blkdiag(R.PEB.Ce, this(i).PEB.Ce);

				R.BMA.Pnames = [R.BMA.Pnames; this(i).BMA.Pnames];
				R.BMA.Pind = [R.BMA.Pind; this(i).BMA.Pind];
				R.BMA.Pind0 = [R.BMA.Pind0; this(i).BMA.Pind0];
				R.BMA.Ep = [R.BMA.Ep; this(i).BMA.Ep];
				R.BMA.Eh = [R.BMA.Eh; this(i).BMA.Eh];
				R.BMA.Ch = blkdiag(R.BMA.Ch, this(i).BMA.Ch);
				R.BMA.Cp = blkdiag(R.BMA.Cp, this(i).BMA.Cp);
				R.BMA.Ce = blkdiag(R.BMA.Ce, this(i).BMA.Ce);
				R.BMA.Pp = [R.BMA.Pp; this(i).BMA.Pp];
			end
		end

		function review (this)
			arguments
				this(1,1)		ni.dcm.PebResults
			end

			DCM.xY = struct('name', cellstr([this.model.region.name]));
			DCM.U.name = cellstr([this.model.condition.name]);
			[DCM.Ep.A, DCM.Ep.B, DCM.Ep.C, DCM.Ep.D] = getDcmMatrices(this.model);
			spm_dcm_peb_review_mod(this.BMA, {DCM});
		end

		function [varargout] = show (this, options)
			arguments
				this(1,1)				ni.dcm.Results
				options.Name(1,1)		string = string(missing)
				options.FileName(1,1)	string = string(missing)
				options.Threshold(1,1)	double {mustBeNonnegative, mustBeLessThanOrEqual(options.Threshold,1)} = 0
				options.SelfConnections(1,1)	logical = true
			end

			if ~(strlength(options.Name) > 0)
				options.Name = "PEB results";
			end
			options = namedargs2cell(options);
			if nargout
				[varargout{1:nargout}] = show@ni.dcm.Results(this, options{:});
			else
				show@ni.dcm.Results(this, options{:});
			end
		end
	end

	methods (Access = private)
		function [R, I] = getPebBmcResults (this)
			nc = size(this.BMA.M.X,2);	% Covariates
			Ep = this.BMA.Ep;
			Cp = this.BMA.Cp;
			if ~isvector(Cp)
				Cp = diag(Cp);
			end
			Cp = reshape(Cp, size(Ep));

			Pp = NaN(size(Ep));
			if isfield(this.BMA, 'K')
				k = find(any(~this.BMA.K));
				for e=1:nc
					if isfield(this.BMA,'Pw') && e == 1
						% Threshold selected commonalities parameters
						Pp(k,e) = this.BMA.Pw(:);
					elseif isfield(this.BMA,'Px') && e == 2
						% Threshold selected group difference parameters
						Pp(k,e) = this.BMA.Px;
					elseif isfield(this.BMA,'Pp')
						% Threshold on posterior probability (all parameters)
						Pp(:,e) = this.BMA.Pp(:,e);
					end
				end
			elseif isfield(this.BMA, 'Pp')
				Pp = this.BMA.Pp;
			end

			I			= getIndices(this.model);
			[ex, pind]	= ismember(I.index, this.BMA.Pind);

			R.Ep = zeros(length(I.index), size(Ep,2));
			R.Cp = ones(length(I.index), size(Ep,2));
			R.Pp = R.Ep;
			R.Ep(ex,:) = Ep(pind(ex),:);
			R.Cp(ex,:) = Cp(pind(ex),:);
			R.Pp(ex,:) = Pp(pind(ex),:);
			R.pval = (1 - spm_Ncdf(abs(R.Ep), 0, R.Cp)) * 2;
		end
	end
end
