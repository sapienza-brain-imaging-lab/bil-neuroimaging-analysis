classdef Anova < ni.glm.basic.BasicGlm
	properties (GetAccess = public, SetAccess = immutable)
		condition(1,:)			string {mustBeNonzeroLengthText}
		contrast(1,:)			ni.glm.contrast.BaseContrast
		repeatedMeasures(1,1)	logical
	end

	properties (Access = private)
		index
		factors
	end

	methods
		% Data are maps in a matrix, with one column for each condition, or in a
		% cell array with one element for each condition. With repeated
		% measures, the rows of the matrix are the subjects. If there are
		% different groups of subjects, use a cell array with one row for each
		% group and one column for each repeated measure: conditions are the
		% elements of this array, in the same order.
		function this = Anova (conditions, contrasts, arg)
			arguments
				conditions(1,:)				string {mustBeNonzeroLengthText}
				contrasts					= string.empty
				arg.repeatedMeasures(1,1)	logical = false
				arg.options(1,1)			ni.glm.GlmOptions = ni.glm.GlmOptions
			end

			if arg.repeatedMeasures
				type = ni.glm.basic.BasicDesignType.AnovaWithin;
			else
				type = ni.glm.basic.BasicDesignType.Anova;
			end
			this = this@ni.glm.basic.BasicGlm(type, arg.options);
			this.condition = conditions;
			this.contrast = ni.glm.contrast.define(contrasts);
			this.repeatedMeasures = arg.repeatedMeasures;
		end
	end

	methods (Access = protected)
		function options = checkOptions (this, options)
			options = checkOptions@ni.glm.basic.BasicGlm(this, options);
			options.serialCorrelation = "none";
		end

		function setData (this, data)
			arguments
				this(1,1)	ni.glm.basic.Anova
				data(:,:)
			end

			if isa(data, 'ni.reference.dataset.Map')
				data = num2cell(data, 1);
			end
			cellfun(@(x)mustBeA(x, 'ni.reference.dataset.Map'), data);
			assert(numel(data) == length(this.condition), ...
				'The data matrix has %d columns but should have %d (number of conditions).', numel(data), length(this.condition));
			n = cellfun(@numel, data);
			this.index = repelem(eye(numel(data)), n(:), 1);
			if this.repeatedMeasures
				% Subject and level of each image
				assert(all(n == n(:,1), 'all'), 'Each subject must have an image for each condition.');
				subject = mat2cell((1:sum(n(:,1)))', n(:,1));
				subject = repmat(subject, 1, size(data, 2));
				level = repelem((1:size(data, 2))', sum(n(:,1)));
				this.factors = [cat(1, subject{:}), level];
			end
			data = cellfun(@(x)x(:), data(:)', UniformOutput=false);
			setData@ni.glm.basic.BasicGlm(this, cat(1, data{:}));
		end

		function dm = buildDesignMatrix (this)
			if isempty(this.prImage)
				error('The design matrix is empty.');
			end
			dm = buildDesignMatrix@ni.glm.basic.BasicGlm(this);
			column = buildBasicModel(ni.glm.predictor.SecondLevelCondition(this.condition), this.index);
			block = ni.glm.dm.Block;
			block = addColumn(block, column);
			dm = addBlock(dm, block);
			dm.contrast = this.contrast;
		end

		function xVi = getAutoCorrelationStructure (this)
			if this.repeatedMeasures
				% Conditions may have different variances and be correlated
				F = struct('levels', max(this.factors(:,2)), 'variance', 1, 'dept', 1);
				Vi = spm_get_vc(this.factors, F);
				xVi.I = this.factors; % factor matrix
				if isscalar(Vi)
					xVi.V  = Vi{1};     % non-sphericity matrix
				else
					xVi.Vi = Vi;        % non-sphericity variance components
				end
			else
				xVi = getAutoCorrelationStructure@ni.glm.basic.BasicGlm(this);
			end
		end
	end
end