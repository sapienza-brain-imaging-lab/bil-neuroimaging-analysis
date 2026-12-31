classdef OneSampleTTest < ni.glm.basic.BasicGlm
	properties (GetAccess = public, SetAccess = immutable)
		condition(1,1)		string
	end

	methods
		function this = OneSampleTTest (condition, options)
			arguments
				condition(1,1)	string {mustBeNonzeroLengthText}
				options(1,1)	ni.glm.GlmOptions = ni.glm.GlmOptions
			end

			this = this@ni.glm.basic.BasicGlm(ni.glm.basic.BasicDesignType.OneSampleTTest, options);
			this.condition = condition;
		end
	end

	methods (Access = protected)		
		function options = checkOptions (this, options)
			options = checkOptions@ni.glm.basic.BasicGlm(this, options);
			options.serialCorrelation = "none";
		end

		function setData (this, data)
			arguments
				this(1,1)	ni.glm.basic.OneSampleTTest
				data(:,1)	ni.reference.dataset.Map
			end

			setData@ni.glm.basic.BasicGlm(this, data);
		end

		function SPM = glm2spm (this, arg)
			F = [this.prImage.file];
			SPM.xY.P = cellstr([F.fullName])';
			SPM.nscan = length(this.prImage);
			SPM.xX.X = ones(SPM.nscan, 1);
			SPM.xX.iH = 1;
			SPM.xX.iC = zeros(1,0);
			SPM.xX.iB = zeros(1,0);
			SPM.xX.iG = zeros(1,0);
			SPM.xX.name = cellstr(this.condition);
			SPM.xX.I = [(1:SPM.nscan)', ones(SPM.nscan,3)];
			SPM.xX.sF = {'sF1'  'sF2'  'sF3'  'sF4'};
			SPM.xX.K = getFilter(this);
			SPM.xC = [];
			SPM.xGX.iGXcalc = 1;
			SPM.xGX.sGXcalc = 'omit';
			SPM.xGX.iGMsca = 9;
			SPM.xGX.sGMsca = '<no grand Mean scaling>';
			SPM.xGX.GM = 0;
			SPM.xGX.iGC = 12;
			SPM.xGX.sGC = '(redundant: not doing AnCova)';
			SPM.xGX.gc = [];
			SPM.xGX.iGloNorm = 9;
			SPM.xGX.sGloNorm = '<no global normalisation>';
			SPM.xM.T = -Inf;
			SPM.xM.TH = -Inf(SPM.nscan, 1);
			SPM.xM.I = 1;
			SPM.xM.VM = [];
			SPM.xM.xs.Analysis_threshold = 'None (-Inf)';
			SPM.xM.xs.Implicit_masking = 'Yes: NaN''s treated as missing';
			SPM.xM.xs.Explicit_masking = 'No';
			SPM.xsDes.Design = 'One sample t-test';
			SPM.xsDes.Global_calculation = 'omit';
			SPM.xsDes.Grand_mean_scaling = '<no grand Mean scaling>';
			SPM.xsDes.Global_normalisation = '<no global normalisation>';
			SPM.xsDes.Parameters = {'1 condition, +0 covariate, +0 block, +0 nuisance';
				'1 total, having 1 degrees of freedom';
				sprintf('leaving %.0f degrees of freedom from %.0f images', SPM.nscan-1, SPM.nscan)};
			SPM.xVi.I = SPM.xX.I;
			SPM.xVi.V = speye(SPM.nscan);
			SPM.xVi.form = 'i.i.d';
			SPM = configureSpm(this, SPM, arg);
			for i=1:length(SPM)
				SPM(i).xGX.rg = [];
			end
		end

		function dm = buildDesignMatrix (this)
			dm = buildDesignMatrix@ni.glm.basic.BasicGlm(this);
			column = buildBasicModel(ni.glm.predictor.SecondLevelCondition(this.condition), ones(length(this.prImage), 1));
			block = ni.glm.dm.Block;
			block = addColumn(block, column);
			dm = addBlock(dm, block);
			dm.contrast = ni.glm.contrast.define(this.condition);
		end
	end
end