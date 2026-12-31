classdef Results < handle
	properties (GetAccess = public, SetAccess = immutable)
		model
	end

	properties (GetAccess = public, SetAccess = protected, Hidden)
		DCM
		BMC
		BMA
	end

	methods (Access = ?ni.dcm.Model, Static)
		function this = estimate (model, DCM)
			arguments
				model(1,1)		ni.dcm.Model
				DCM(1,:)		struct
			end

			% SPM calls these functions by name: the compiler cannot find them
			%#function spm_int spm_int_D spm_LAP_ph spm_LAP_pg

			C = onCleanup(setSpmCmdLineDefault());
			this = ni.dcm.Results(model);
			if isscalar(DCM)
				this.DCM = spm_dcm_fit(DCM);
			else
				DCM = num2cell(DCM);
				DCM(1) = spm_dcm_fit(DCM(1));
				[this.DCM, this.BMC] = spm_dcm_bmr(DCM, {'none'});
			end
		end
	end

	methods (Access = public, Static)
		function this = load (fileName)
			arguments
				fileName(1,1)		string
			end

			fileName = io.checkfile(fileName, Extension="mat", MustExist=true);
			val = load(fileName);
			this = ni.dcm.Results(val.model);
			this.DCM = val.DCM;
			if isfield(val, 'BMC')
				this.BMC = val.BMC;
			end
			if isfield(val, 'BMA')
				this.BMA = val.BMA;
			end
		end
	end

	methods (Access = protected)
		function this = Results (model)
			this.model = model;
		end
	end

	methods
		function save (this, fileName)
			arguments
				this(1,1)		ni.dcm.Results
				fileName(1,1)	string {mustBeNonzeroLengthText}
			end

			model = this.model; %#ok<NASGU,PROPLC>
			DCM = this.DCM; %#ok<NASGU,PROPLC>
			vars = {"model", "DCM"};
			if ~isempty(this.BMC)
				BMC = this.BMC; %#ok<NASGU,PROPLC>
				vars{end+1} = "BMC";
			end
			if ~isempty(this.BMA)
				BMA = this.BMA; %#ok<NASGU,PROPLC>
				vars{end+1} = "BMA";
			end

			fileName = io.checkfile(fileName, Extension="mat", CreateParent=true);
			save(fileName, vars{:});
		end

		function M = matrices (this)
			DCMm = this.DCM{1};
			I = getIndices(this.model);
			M.A.effectSize = makeMatrix(DCMm.Ep.A, I.mindex(I.matrix == 1));
			M.B.effectSize = makeMatrix(DCMm.Ep.B, I.mindex(I.matrix == 2));
			M.C.effectSize = makeMatrix(DCMm.Ep.C, I.mindex(I.matrix == 3));
			M.D.effectSize = makeMatrix(DCMm.Ep.D, I.mindex(I.matrix == 4));
			M.A.probability = DCMm.Pp.A;
			M.B.probability = DCMm.Pp.B;
			M.C.probability = DCMm.Pp.C;
			M.D.probability = DCMm.Pp.D;

			if ~isempty(this.BMA)
				bma = bmaResults(this, this.BMA);
				M.A.BMA.mean = bma.Ep.A;
				M.B.BMA.mean = bma.Ep.B;
				M.C.BMA.mean = bma.Ep.C;
				M.D.BMA.mean = bma.Ep.D;
				M.A.BMA.variance = bma.Cp.A;
				M.B.BMA.variance = bma.Cp.B;
				M.C.BMA.variance = bma.Cp.C;
				M.D.BMA.variance = bma.Cp.D;
			end

			function M = makeMatrix (values, indices)
				M = NaN(size(values));
				M(indices) = values(indices);
			end
		end

		function T = table (this)
			arguments
				this(1,:)		ni.dcm.Results
			end

			data = repmat({table}, size(this));
			for i=1:length(this)
				data{i} = dcmTable(this(i));
			end
			T = cat(1, data{:});
		end

		function [BMA, T] = bma (this)
			arguments
				this(1,:)		ni.dcm.Results
			end

			if numel(this) < 2
				BMA = struct([]);
				T = table;
				return;
			end
			if ~isscalar(unique([this.model]))
				error('You are combining individual results with different models.');
			end

			C = onCleanup(setSpmCmdLineDefault());
			GCM = cat(1, this.DCM);
			BMA = spm_dcm_bma(GCM);
			for i=1:length(this)
				this(i).BMA = BMA.SUB(i);
			end
			T = bmaTable(this, BMA);
		end

		function PEB = peb (this, options, arg)
			arguments
				this(1,:)		ni.dcm.Results
				options(1,1)	ni.dcm.PebOptions = ni.dcm.PebOptions
				arg.?ni.dcm.PebOptions
			end

			fn = fieldnames(arg);
			for i=1:length(fn)
				options.(fn{i}) = arg.(fn{i});
			end

			if length(this) < 2
				error('You have to combine multiple individual results for a PEB.');
			end
			if ~isscalar(unique([this.model]))
				error('You are combining individual results with different models.');
			end

			GCM = cat(1, this.DCM);
			GCM = GCM(:,1);

			if ~isempty(options.model)
				assert(size(options.model,1) == length(this), 'Matrix dimensions must agree.');
			else
				options.model = ones(length(this),1);
			end

			% Design matrix
			M.Q = char(options.covarianceComponents);
			M.X = options.model;
			M.alpha = 1;
			M.beta = 16;
			M.hE = 0;
			M.hC = 1/16;

			% PEB
			C = onCleanup(setSpmCmdLineDefault());
			[PEB, GCM] = spm_dcm_peb(GCM, M, cellstr(options.fields));
			for i=1:length(this)
				this(i).DCM = GCM(i);
			end

			% BMC (BMR)
			if ~options.greedySearch
				try
					K = getPebBmcModels(this(1).model, options.fields);
				catch
					warning('Too many switchable elements in the DCM model: performing a greedy search instead.');
					options.greedySearch = true;
				end
			end

			if options.greedySearch
				[BMAp, BMR] = spm_dcm_peb_bmc(PEB);
			elseif size(K,1) > 1
				K(:,(end+1):length(PEB.Pnames)) = 1;
				[BMAp, BMR] = spm_dcm_peb_bmc(PEB, K);
			else	% No models to compare
				BMAp = PEB;
				BMR = [];
			end

			PEB = ni.dcm.PebResults(this(1).model, options, GCM, PEB, BMAp, BMR);
		end

		function disp (this)
			disp(table(this));
		end

		function [varargout] = show (this, name, options)
			arguments
				this(1,1)				ni.dcm.Results
				name.Name(1,1)			string = string(missing)
				options.FileName(1,1)	string = string(missing)
				options.Threshold(1,1)	double {mustBeNonnegative, mustBeLessThanOrEqual(options.Threshold,1)} = 0
				options.SelfConnections(1,1)	logical = true
			end

			if ~(strlength(name.Name) > 0)
				name.Name = "DCM " + this.DCM{1}.name;
			end
			ni.internal.require("ni.dcm.resultsUi", "BIL Neuroimaging UI Toolbox");
			[P,M] = ni.dcm.resultsUi(this, name.Name, options);
			if nargout > 1
				varargout = {P, M};
			elseif nargout > 0
				varargout = {P};
			end
		end
	end

	methods (Access = private)
		function T = dcmTable (this)
			I = getIndices(this.model);
			T = getTable(this.model, I);

			DCMm = this.DCM{1};
			Ep = [DCMm.Ep.A(:); DCMm.Ep.B(:); DCMm.Ep.C(:); DCMm.Ep.D(:)];
			T.EffectSize = Ep(I.index);
			Pp = [DCMm.Pp.A(:); DCMm.Pp.B(:); DCMm.Pp.C(:); DCMm.Pp.D(:)];
			T.Probability = Pp(I.index);

			T.Matrix = [];
			T.Model(:) = string(DCMm.name);
			T = movevars(T, 'Model', 'Before', 1);

			T = bmaTable(this, this.BMA, T, I);
		end

		function T = bmaTable (this, BMA, T, I)
			if nargin < 4
				I = getIndices(this.model);
				T = getTable(this.model, I);
			end

			BMA = bmaResults(this, BMA);
			if isempty(BMA)
				T.BMAmean(:) = NaN;
				T.BMAvariance(:) = NaN;
			else
				Ep = [BMA.Ep.A(:); BMA.Ep.B(:); BMA.Ep.C(:); BMA.Ep.D(:)];
				T.BMAmean = Ep(I.index);
				Cp = [BMA.Cp.A(:); BMA.Cp.B(:); BMA.Cp.C(:); BMA.Cp.D(:)];
				T.BMAvariance = Cp(I.index);
			end
		end

		function BMA = bmaResults (this, BMA)
			if isempty(BMA)
				BMA = [];
			else
				%-Exponentiate coupling parameters if a two-state model
				if this.model.statesPerRegion == 2
					BMA.Ep.A = exp(BMA.Ep.A);
					BMA.Ep.B = exp(BMA.Ep.B);
					BMA.Ep.D = exp(BMA.Ep.D);
				end
			end
		end
	end
end

function C = setSpmCmdLineDefault
	val = spm_get_defaults('cmdline');
	spm_get_defaults('cmdline', 1);
	C = @()spm_get_defaults('cmdline', val);
end
