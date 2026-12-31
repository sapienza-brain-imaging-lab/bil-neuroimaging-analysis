classdef DesignMatrix
	properties (GetAccess = public, SetAccess = private)
		glm(1,:)					ni.glm.Glm
		block(1,:)					ni.glm.dm.Block
		numRows(1,1)				double {mustBeInteger, mustBeNonnegative} = 0
		numColumns(1,1)				double {mustBeInteger, mustBeNonnegative} = 0
		scanSpecificEffects(1,1)	logical = true
	end

	properties (GetAccess = public, SetAccess = private, Dependent)
		X(:,:)						double {mustBeReal, mustBeFinite}
		Xname(1,:)					string
		ofInterest(1,:)				logical
	end

	properties (GetAccess = public, SetAccess = private, Dependent)
		Y
	end

	properties (GetAccess = {?ni.glm.dm.DesignMatrix, ?ni.glm.contrast.BaseContrast, ?ni.spm12.results}, SetAccess = private, Dependent)
		effects
	end

	properties (GetAccess = public, SetAccess = public)
		Yname(1,1)		string = "Observation"
	end

	properties (GetAccess = public, SetAccess = public)
		contrast(1,:)	ni.glm.contrast.BaseContrast = ni.glm.contrast.Contrast.empty
	end

	properties (GetAccess = public, SetAccess = private)
		efficiency(1,1)	double = NaN
	end

	properties (Access = private)
		start			= 1
		resolution		= 1
	end

	methods
		function this = DesignMatrix (block, glm, arg)
			arguments
				block(1,:)						ni.glm.dm.Block = ni.glm.dm.Block.empty
				glm								ni.glm.Glm {mustBeScalarOrEmpty} = ni.glm.fmri.FmriGlm.empty
				arg.scanSpecificEffects(1,1)	logical = true
			end

			this.glm = glm;
			this.scanSpecificEffects = arg.scanSpecificEffects;
			if ~isempty(block)
				this = addBlock(this, block);
				this = computeEfficiency(this);
			end
		end

		function X = get.X (this)
			X = zeros(this.numRows, this.numColumns);
			for i=1:length(this.block)
				X(this.block(i).rowIndex, this.block(i).columnIndex) = this.block(i).columnValue;
			end
		end

		function Xname = get.Xname (this)
			Xname = strings(1, this.numColumns);
			for i=1:length(this.block)
				if this.scanSpecificEffects
					name = this.block(i).columnName;
				else
					columns = this.block(i).column;
					name = [columns.columnName];
					name(~[columns.ofInterest]) = this.block(i).name + " " + name(~[columns.ofInterest]);
				end
				Xname(this.block(i).columnIndex) = name;
			end
		end

		function Y = get.Y (this)
			Y = (0:(this.numRows-1)) * this.resolution + this.start;
		end

		function effects = get.effects (this)
			% Predictors of all runs, with the name, suffix and position of
			% their columns. Single columns have the name of the predictor
			effects = struct('predictor', {}, 'type', {}, 'suffix', {}, 'name', {}, 'index', {});
			if isempty(this.block)
				return;
			end
			column = [this.block.column];
			[predictor, first, idx] = unique(arrayfun(@(x)x.predictor.name, column), 'stable');
			for i=1:length(predictor)
				c = column(idx == i);
				[columnName, ~, j] = unique([c.columnName], 'stable');
				position = [c.columnIndex];
				effects(i).predictor = predictor(i);
				effects(i).type = column(first(i)).predictor.type;
				if isscalar(columnName)
					effects(i).suffix = "";
				else
					effects(i).suffix = extractAfter(columnName, strlength(predictor(i)));
				end
				effects(i).name = predictor(i) + effects(i).suffix;
				effects(i).index = arrayfun(@(k)unique(position(j == k)), 1:length(columnName), 'UniformOutput', false);
			end
		end

		function ofInterest = get.ofInterest (this)
			ofInterest = false(1, this.numColumns);
			ofInterest([this.block.columnIndex]) = [this.block.ofInterest];
		end

		function this = set.contrast (this, contrast)
			this.contrast = apply(contrast, this);
			added = setdiff(string([this.contrast.name]), string([contrast.name]));
			if length(this.contrast) > length(contrast) + length(added)
				error('ni:glm:contrast', 'Two contrasts have the same name.');
			end
		end
	end

	methods (Access = public, Sealed)
		function this = setupYscale (this, start, resolution)
			arguments
				this(1,1)	ni.glm.dm.DesignMatrix
				start(1,1)	double {mustBeReal, mustBeFinite}
				resolution(1,1)	double {mustBeReal, mustBeFinite, mustBePositive}
			end

			this.start = start;
			this.resolution = resolution;
		end

		function [varargout] = show (this, ax, arg)
			arguments
				this(1,1)			ni.glm.dm.DesignMatrix
				ax					{mustBeScalarOrEmpty, mustBeA(ax, ["matlab.ui.Figure","matlab.graphics.axis.Axis"])} = matlab.ui.Figure.empty
				arg.Visible(1,1)	logical = true
			end

			ax = show(ni.glm.dm.DesignMatrixSpec(this), ax, Visible=arg.Visible);
			if nargout
				varargout = {ax};
			end
		end

		function saveImage (this, fileName)
			arguments
				this(1,1)			ni.glm.dm.DesignMatrix
				fileName(1,1)		string
			end

			saveImage(ni.glm.dm.DesignMatrixSpec(this), fileName);
		end

		function C = effectsOfInterest (this)
			arguments
				this(1,1)	ni.glm.dm.DesignMatrix
			end

			c = [this.block.column];
			p = [c.predictor];
			i = [p.ofInterest];
			if any(i)
				p = p(i);
			end
			name = unique([p.name], 'stable');
			C = ni.glm.contrast.Contrast("effects of interest", "F", name, eye(length(name)));
			C = apply(C, this);
		end

		function [predictors, indices] = findPredictors (this, names)
			arguments
				this(1,1)	ni.glm.dm.DesignMatrix
				names(1,:)	string
			end

			predictors = cell(size(names));
			indices = repmat({zeros(3,0)}, size(names));

			columnSets = {this.block.column};
			if this.scanSpecificEffects % No scan specific effects: take first run
				folds = arrayfun(@(x,y)repmat(y,1,x), cellfun(@length, columnSets), 1:length(columnSets), UniformOutput=false);
			else
				folds = arrayfun(@(x)ones(1,x), cellfun(@length, columnSets), UniformOutput=false);
			end
			columnSets = [columnSets{:}];
			folds = [folds{:}];
			[name,i,index] = unique(arrayfun(@(x)x.predictor.name, columnSets));

			[ex, columnIdx] = ismember(names, name);
			for j=find(ex)
				idx = index == columnIdx(j);
				column = columnSets(i(columnIdx(j)));
				predictors{j} = column.predictor;
				numEffects = column.numColumns;
				indices{j} = [columnSets(idx).columnIndex;
					repmat(1:numEffects, 1, sum(idx));
					kron(folds(idx), ones(1, numEffects))];
				[~,k] = unique(indices{j}(1,:), "sorted", "first");
				indices{j} = indices{j}(:,k);
			end
		end

		function names = predictorNames (this, type)
			arguments
				this(1,1)	ni.glm.dm.DesignMatrix
				type		ni.glm.predictor.PredictorType {mustBeScalarOrEmpty} = ni.glm.predictor.PredictorType.empty
			end

			c = [this.block.column];
			p = [c.predictor];
			p = p([p.ofInterest]);
			if ~isempty(type)
				p = p(ismember([p.type], type));
			end
			names = unique(string([p.name]), 'stable');
		end

		function names = effectNames (this, type)
			% Names of the columns of the predictors of interest
			arguments
				this(1,1)	ni.glm.dm.DesignMatrix
				type		ni.glm.predictor.PredictorType {mustBeScalarOrEmpty} = ni.glm.predictor.PredictorType.empty
			end

			[~, idx] = ismember(predictorNames(this, type), [this.effects.predictor]);
			names = [string.empty(1,0), this.effects(idx).name];
		end

		function C = dummyContrasts (this, type)
			% One contrast for each predictor, and for each of its columns
			arguments
				this(1,1)	ni.glm.dm.DesignMatrix
				type		ni.glm.predictor.PredictorType {mustBeScalarOrEmpty} = ni.glm.predictor.PredictorType.empty
			end

			names = predictorNames(this, type);
			if isempty(names)
				C = ni.glm.contrast.Contrast.empty;
			else
				C = arrayfun(@(name)ni.glm.contrast.Contrast(name, "T", name, 1), names);
				C = apply(C, this);
			end
		end
	end

	methods (Access = ?ni.glm.Glm)
		function this = addBlock (this, block)
			this.block		= [this.block, block];
			this.numRows	= sum([this.block.numRows]);
			this.block		= configure(this.block, this.scanSpecificEffects);
			this.numColumns = max(arrayfun(@(x)max(x.columnIndex), this.block));
		end
	end

	methods (Access = private)
		function this = computeEfficiency (this)
			if isempty(this.contrast)
				this.efficiency = NaN;
			else
				c = this.contrast(~isConjunction(this.contrast));
				c = cat(1, c.coefficient);
				st = warning('off', 'MATLAB:nearlySingularMatrix');
				x = this.X;
				x = x' * x;
				this.efficiency = 1 / trace(c / x * c');
				warning(st);
			end
		end
	end
end
