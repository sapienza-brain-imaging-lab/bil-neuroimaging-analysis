classdef Model < handle & mixin.comparable & mixin.serializable
	properties (GetAccess = public, SetAccess = ?io.serializer)
		region(1,:)					ni.dcm.Region
		condition(1,:)				ni.dcm.Condition = ni.dcm.Condition.empty
		removeOtherConditions(1,1)	logical = true
	end

	properties (GetAccess = public, SetAccess = private)
		connection(1,:)				ni.dcm.Connection
		effect(1,:)					ni.dcm.Effect = ni.dcm.Effect.empty
		modulation(1,:)				ni.dcm.Modulation = ni.dcm.Modulation.empty
	end

	properties (Access = public)
		modelType(1,1)				string {mustBeMember(modelType, ["auto", "standard", "stochastic", "spectral"])} = "auto"
		statesPerRegion(1,1)		double {mustBeMember(statesPerRegion, [1,2])} = 1
		centerInput(1,1)			logical = false
		betweenSessionEffects(1,1)	logical = false
		TE(1,1)						double {mustBeReal, mustBeFinite, mustBePositive} = 0.05
	end

	methods
		function this = Model (arg)
			arguments
				arg.regions(1,:)				ni.dcm.Region
				arg.conditions(1,:)				ni.dcm.Condition
				arg.removeOtherConditions(1,1)	logical = true
			end

			this.region = arg.regions;
			this.condition = arg.conditions;
			this.removeOtherConditions = arg.removeOtherConditions;
			connect(this, this.region, this.region); % Self-connections
		end

		function M = matrices (this)
			[M.A, M.B, M.C, M.D] = getDcmMatrices(this);
			M.A = M.A > 0;
			M.B = M.B > 0;
			M.C = M.C > 0;
			M.D = M.D > 0;
		end

		function connection = connect (this, source, destination, arg)
			arguments
				this(1,1)			ni.dcm.Model
				source(1,:)			ni.dcm.Region
				destination(1,:)	ni.dcm.Region
			end

			arguments (Repeating)
				arg(1,1)			string {mustBeMember(arg, ["switchable","reciprocal"])}
			end

			connection = ni.dcm.Connection(source, destination);
			verifyRegions(this, [connection.source]);
			verifyRegions(this, [connection.destination]);
			arg = string([arg{:}]);
			if any(arg == "switchable")
				connection = connection.switchable();
			end
			this.connection = unique([this.connection, connection], 'stable', 'last');
			if any(arg == "reciprocal")
				if any(arg == "switchable")
					connection = [connection, connect(this, destination, source, "switchable")];
				else
					connection = [connection, connect(this, destination, source)];
				end
			end
		end

		function effect = drive (this, condition, region, arg)
			arguments
				this(1,1)			ni.dcm.Model
				condition(1,:)		ni.dcm.Condition
				region(1,:)			ni.dcm.Region
			end

			arguments (Repeating)
				arg(1,1)			string {mustBeMember(arg, ["switchable","reciprocal"])}
			end

			effect = ni.dcm.Effect(condition, region);
			verifyConditions(this, [effect.condition]);
			verifyRegions(this, [effect.region]);
			arg = string([arg{:}]);
			if any(arg == "switchable")
				effect = effect.switchable();
			end
			this.effect = unique([this.effect, effect], 'stable', 'last');
		end

		function modulation = modulate (this, source, connection, arg)
			arguments
				this(1,1)			ni.dcm.Model
				source(1,:)			{mustBeA(source, ["char","cell","string","ni.dcm.Condition","ni.dcm.Region"])}
				connection(1,:)		ni.dcm.Connection
			end

			arguments (Repeating)
				arg(1,1)			string {mustBeMember(arg, "switchable")}
			end

			modulation = ni.dcm.Modulation(source, connection);
			source = [modulation.source];
			isCondition = arrayfun(@(x)isa(x, 'ni.dcm.Condition'), source);
			verifyConditions(this, source(isCondition));
			verifyRegions(this, source(~isCondition));
			verifyConnections(this, [modulation.connection]);
			arg = string([arg{:}]);
			if any(arg == "switchable")
				modulation = modulation.switchable();
			end
			this.modulation = unique([this.modulation, modulation], 'stable', 'last');
		end

		function results = estimate (this, results, regions, arg, earg, sarg, dcmarg)
			arguments
				this(1,1)							ni.dcm.Model
				results(1,1)						ni.results.Results
				regions(1,:)						ni.region.Region
				arg.extractionOptions(1,1)			ni.results.ExtractionOptions = ni.results.ExtractionOptions
				arg.summaryOptions(1,:)				ni.region.SummaryOptions = ni.region.SummaryOptions.empty
				earg.?ni.results.ExtractionOptions
				sarg.summaryFcn(1,1)				string
				sarg.numComponents(1,1)				double {mustBeInteger, mustBePositive}
				dcmarg.BMR(1,1)						logical = false
				dcmarg.name(1,1)					string = "dcm"
				dcmarg.priorsFrom(1,:)				ni.dcm.Results = ni.dcm.Results.empty
				dcmarg.forceRegionEstimation(1,1)	logical = false
			end

			if isempty(this.region)
				error('You cannot estimate a DCM without any region.');
			end
			if isempty(this.connection)
				error('You cannot estimate a DCM without any connection.');
			end
			[eoptions, soptions] = ni.results.internal.validateExtractionOptions(regions, arg, earg, sarg);
			[ex,j] = ismember(string([this.region.originalName]), string([regions.name]));
			if ~all(ex)
				error('Region "%s" is included in the model but its definition has not been specified.\n', this.region(find(~ex,1)).name);
			end
			regions = regions(j);
			if length(soptions) > 1
				soptions = soptions(j);
			end

			glm = results.glm;
			if ~isa(glm, 'ni.glm.fmri.FmriGlm')
				error('DCM models must be applied to the results of first-level fMRI GLM models.');
			end

			origConditions = string([this.condition.originalName]);
			glmConditions = string([results.glm.paradigm.condition.name]);
			ex = ismember(origConditions, glmConditions);
			if ~all(ex)
				error('Condition "%s" is included in the DCM model but was not found in the GLM design matrix.\n', origConditions(find(~ex,1)));
			end

			[ex,j] = ismember(glmConditions, origConditions);
			glmConditions = glmConditions(ex);
			conditionIndices = accumarray(j(:)+1, (1:length(j))', [], @(x){x});
			conditionIndices(1) = [];

			[data, X0] = readRegionData(results, regions, glmConditions, this.removeOtherConditions, eoptions, soptions);

			[A,B,C,D] = getDcmMatrices(this);
			conditions = string([this.condition.name]);
			nc = length(conditions);
			tr = results.glm.data(1).repetitionTime;
			if nc
				U.dt   = tr / results.glm.options.microtimeResolution;
				U.u    = computeStimulusFunctionMatrix(results.glm, conditions, conditionIndices);
				U.name = cellstr(conditions);
			else
				U.u    = zeros(size(data,1),1);
				U.name = {'null'};
			end

			DCM         = struct;
			DCM.name	= char(dcmarg.name);
			DCM.v       = size(data,1);
			DCM.n       = length(regions);
			DCM.a       = double(A ~= 0);
			DCM.b       = double(B ~= 0);
			DCM.c       = double(C ~= 0);
			DCM.d       = double(D ~= 0);
			DCM.U       = U;
			DCM.Y.dt    = tr;
			DCM.Y.X0    = X0;
			DCM.Y.y     = data;
			DCM.Y.name  = cellstr([this.region.name]);
			DCM.Y.Q     = spm_Ce(ones(1,DCM.n) * DCM.v);
			DCM.xY      = struct('name', DCM.Y.name, 'xyz', [0 0 0], 'spec', [], 's', 1);
			DCM.TE      = this.TE;
			DCM.delays  = ones(length(regions),1) * (results.glm.options.microtimeOnset-1) * tr / results.glm.options.microtimeResolution;
			DCM.options.two_state  = double(this.statesPerRegion == 2);
			DCM.options.stochastic = 0;
			DCM.options.centre     = double(this.centerInput);
			DCM.options.induced	   = 0;
			DCM.options.nograph    = true;
			if dcmarg.forceRegionEstimation && length(this.region) > 8
				DCM.options.maxnodes = length(this.region);
			end
			DCM.M.nograph		   = true;
			DCM.M.noprint          = false;
			switch this.modelType
				case "auto"
					if nc == 0
						if any(D(:))
							DCM.options.stochastic = 1;
						else
							DCM.options.induced = 1;
						end
					end
				case "stochastic"
					DCM.options.stochastic = 1;
				case "spectral"
					DCM.options.induced = 1;
			end
			DCM.options.nonlinear  = double(any(D(:)));
			if ~DCM.options.nonlinear
				DCM.d = zeros([size(DCM.d,1), size(DCM.d,2), 0]);
			end
			if this.betweenSessionEffects && DCM.options.induced && nc == 0 && length(results.dataset) > 1
				% Make DCM.Y.y a cell array with one element per session
				nscan = [results.dataset.numFrames] - [results.dataset.startFrames];
				sesrow = [0, cumsum(nscan)];
				sesrow = arrayfun(@(n,r) (1:n)+r, nscan, sesrow(1:end-1), 'UniformOutput', false);
				DCM.Y.y = cellfun(@(r)DCM.Y.y(r,:), sesrow, 'UniformOutput', false);
				DCM.b = DCM.a;
			end

			for i=1:length(dcmarg.priorsFrom)
				DCM = takePriorsFrom(this, DCM, dcmarg.priorsFrom(i));
			end

			if dcmarg.BMR
				DCM = generateReducedModels(DCM, A, B, C, D);
			end

			results = ni.dcm.Results.estimate(this, DCM);
		end

		function T = table (this)
			arguments
				this(1,1)	ni.dcm.Model
			end

			T = getTable(this);
			T.Matrix = [];
		end

		function [varargout] = show (this, parent, arg)
			arguments
				this(1,1)			ni.dcm.Model
				parent				matlab.ui.container.Container {mustBeScalarOrEmpty} = matlab.ui.container.Container.empty
				arg.FileName(1,1)	string = string(missing)
				arg.SelfConnections(1,1)	logical = true
			end

			ni.internal.require("ni.dcm.plot", "BIL Neuroimaging UI Toolbox");
			arg = namedargs2cell(arg);
			P = ni.dcm.plot(this, parent, arg{:});
			if nargout
				varargout = {P};
			end
		end
	end

	methods (Access = ?ni.dcm.Results)
		function model = getPebBmcModels (this, fields)
			arguments
				this(1,1)	ni.dcm.Model
				fields(1,:)	string {mustBeMember(fields, ["A","B","C","D","all"])} = "all"
			end

			[A,B,C,D] = getDcmMatrices(this);
			if ~any(fields == "all")
				if ~any(fields == "A"), A(:) = 0; end
				if ~any(fields == "B"), B(:) = 0; end
				if ~any(fields == "C"), C(:) = 0; end
				if ~any(fields == "D"), D(:) = 0; end
			end
			coeff = [A(:); B(:); C(:); D(:)]';
			model = getModelPermutations(coeff);
		end
	end

	methods (Access = private)
		function initialize (this)
			connect(this, this.region, this.region); % Self-connections
		end

		function verifyRegions (this, region)
			j = ~ismember(region, this.region);
			if any(j)
				errorString('Region "%s" does not exist in this DCM model.', [region(j).name]);
			end
		end

		function verifyConditions (this, condition)
			j = ~ismember(condition, this.condition);
			if any(j)
				errorString('Condition "%s" does not exist in this DCM model.', [condition(j).name]);
			end
		end

		function verifyConnections (this, connection)
			j = ~ismember(connection, this.connection);
			if any(j)
				errorString('Connection between "%s" and "%s" does not exist in this DCM model.', toString([connection(j).source]), toString([connection(j).destination]));
			end
		end

		function DCMd = takePriorsFrom (this, DCMd, results)
			DCMs = results.DCM{1};
			Is = getIndices(results.model);
			Id = getIndices(this);

			n = length(this.region);
			c = length(this.condition);

			if ~isfield(DCMd.options, 'P')
				DCMd.options.P.A = zeros(n,n);
				DCMd.options.P.B = zeros(n,n,c);
				DCMd.options.P.C = zeros(n,c);
				DCMd.options.P.D = zeros(n,n,n);
				DCMd.options.P.transit = sparse(n,1);
				DCMd.options.P.decay   = sparse(1,1);
				DCMd.options.P.epsilon = sparse(1,1);
			end

			srcIdx = Is.mindex(Is.matrix == 1);
			dstIdx = Id.mindex(Id.matrix == 1);
			[ex, idx] = ismember(this.connection, results.model.connection);
			DCMd.options.P.A(dstIdx(ex)) = DCMs.Ep.A(srcIdx(idx(ex)));

			srcIdx = Is.mindex(Is.matrix == 3);
			dstIdx = Id.mindex(Id.matrix == 3);
			[ex, idx] = ismember(this.effect, results.model.effect);
			DCMd.options.P.C(dstIdx(ex)) = DCMs.Ep.C(srcIdx(idx(ex)));

			isConditionD = arrayfun(@(x)isa(x.source, 'ni.dcm.Condition'), this.modulation);
			isConditionS = arrayfun(@(x)isa(x.source, 'ni.dcm.Condition'), results.model.modulation);

			srcIdx = Is.mindex(Is.matrix == 2);
			dstIdx = Id.mindex(Id.matrix == 2);
			[ex, idx] = ismember(this.modulation(isConditionD), results.model.modulation(isConditionS));
			DCMd.options.P.B(dstIdx(ex)) = DCMs.Ep.B(srcIdx(idx(ex)));

			srcIdx = Is.mindex(Is.matrix == 4);
			dstIdx = Id.mindex(Id.matrix == 4);
			[ex, idx] = ismember(this.modulation(~isConditionD), results.model.modulation(~isConditionS));
			DCMd.options.P.D(dstIdx(ex)) = DCMs.Ep.D(srcIdx(idx(ex)));
		end
	end

	methods (Hidden)
		function I = getIndices (this)
			% I.matrix  matrix (A=1, B=2, C=3, D=4)
			% I.source  index of source into regions/conditions
			% I.dest    index of destination into regions/connections
			% I.mindex  index into matrix
			% I.index   global index (into [A(:), B(:), C(:), D(:)])

			n = length(this.region);
			c = length(this.condition);

			[~,src] = ismember([this.connection.source], this.region);
			[~,dst] = ismember([this.connection.destination], this.region);
			A = sub2ind([n,n], dst, src);
			A = [src; dst; A];
			A(4,:) = 1;

			if isempty(this.effect)
				C = zeros(4,0);
			else
				[~,src] = ismember([this.effect.condition], this.condition);
				[~,dst] = ismember([this.effect.region], this.region);
				C = sub2ind([n,c], dst, src);
				C = [src; dst; C];
			end
			C(4,:) = 3;

			isCondition = arrayfun(@(x)isa(x.source, 'ni.dcm.Condition'), this.modulation);
			cmodulation = this.modulation(isCondition);
			rmodulation = this.modulation(~isCondition);

			if isempty(cmodulation)
				B = zeros(4,0);
			else
				[~,src] = ismember([cmodulation.source], this.condition);
				[~,dst] = ismember([cmodulation.connection], this.connection);
				B = sub2ind([n*n,c], A(3, dst), src);
				B = [src; dst; B];
			end
			B(4,:) = 2;

			if isempty(rmodulation)
				D = zeros(4,0);
			else
				[~,src] = ismember([rmodulation.source], this.region);
				[~,dst] = ismember([rmodulation.connection], this.connection);
				D = sub2ind([n*n,n], A(3, dst), src);
				D = [src; dst; D];
			end
			D(4,:) = 4;

			A(5,:) = A(3,:);
			B(5,:) = B(3,:) + n*n;
			C(5,:) = C(3,:) + n*n + n*n*c;
			D(5,:) = D(3,:) + n*n + n*n*c + n*c;
			ind = [A, C, B, D];

			I.matrix = ind(4,:);
			I.source = ind(1,:);
			I.dest   = ind(2,:);
			I.mindex = ind(3,:);
			I.index  = ind(5,:);
		end

		function T = getTable (this, I)
			if nargin < 2, I = getIndices(this); end

			j = I.matrix == 1;
			TA = makeTable("A", "Connection", ...
				string([this.region(I.source(j)).name])', ...
				string([this.region(I.dest(j)).name])', ...
				toString(this.connection)');
			TA.Type(1:length(this.region)) = "SelfConnection";

			j = I.matrix == 3;
			TC = makeTable("C", "Effect", ...
				string([this.condition(I.source(j)).name])', ...
				string([this.region(I.dest(j)).name])', ...
				toString(this.effect)');

			isCondition = arrayfun(@(x)isa(x.source, 'ni.dcm.Condition'), this.modulation);
			j = I.matrix == 2;
			TB = makeTable("B", "Modulation", ...
				string([this.condition(I.source(j)).name])', ...
				toString(this.connection(I.dest(j)))', ...
				toString(this.modulation(isCondition))');

			j = I.matrix == 4;
			TD = makeTable("D", "Modulation", ...
				string([this.region(I.source(j)).name])', ...
				toString(this.connection(I.dest(j)))', ...
				toString(this.modulation(~isCondition))');
			T = [TA;TC;TB;TD];

			function T = makeTable (matrix, type, source, destination, name)
				if isempty(source)
					T = table;
				else
					T = array2table( [...
						repmat([matrix, type], length(source), 1), ...
						source, destination, name], ...
						VariableNames=["Matrix", "Type", "Source", "Destination", "Name"]);
				end
			end
		end

		function [A,B,C,D] = getDcmMatrices (this, I)
			if nargin < 2, I = getIndices(this); end
			n = length(this.region);
			c = length(this.condition);

			j = I.matrix == 1;
			A = zeros(n);
			A(I.mindex(j)) = 1 + [this.connection.isSwitchable];

			j = I.matrix == 3;
			C = zeros(n,c);
			C(I.mindex(j)) = 1 + [this.effect.isSwitchable];

			isCondition = arrayfun(@(x)isa(x.source, 'ni.dcm.Condition'), this.modulation);
			j = I.matrix == 2;
			B = zeros(n,n,c);
			B(I.mindex(j)) = 1 + [this.modulation(isCondition).isSwitchable];

			j = I.matrix == 4;
			D = zeros(n,n,n);
			D(I.mindex(j)) = 1 + [this.modulation(~isCondition).isSwitchable];
		end
	end

	properties (Access = private, Constant)
		customizeEncoding = @customizeEncoding
	end

	methods (Access = protected, Static)
		function this = constructObject (decoder)
			props = decoder.Properties;
			if ~isfield(props, 'removeOtherConditions')
				props.removeOtherConditions = true;
			end
			this = ni.dcm.Model( ...
				regions = props.regions, ...
				conditions = props.conditions, ...
				removeOtherConditions = props.removeOtherConditions);
			decoder.Properties = rmfield(props, ["regions","conditions","removeOtherConditions"]);
		end
	end
end

function U = computeStimulusFunctionMatrix (glm, conditions, conditionIndices)
	nscan = [glm.data.numFrames] - [glm.data.startFrames];
	U = cell(size(nscan));
	SPM.xBF.dt = glm.data(1).repetitionTime / glm.options.microtimeResolution;
	SPM.xBF.T = glm.options.microtimeResolution;
	SPM.xBF.UNITS = 'secs';
	SPM.xY.RT = glm.data(1).repetitionTime;
	for i=1:length(nscan)
		prot = glm.protocol(i);
		SPM.nscan = nscan(i);
		SPM.Sess = struct;
		for j=1:length(conditions)
			row = ismember(prot.trialType, string([glm.paradigm.condition(conditionIndices{j}).name]));
			if ~any(row)
				continue;
			end
			SPM.Sess.U(j).name	= {char(conditions(j))};
			SPM.Sess.U(j).ons	= prot.onset(row);
			SPM.Sess.U(j).dur	= prot.duration(row);
			SPM.Sess.U(j).orth	= true;
			SPM.Sess.U(j).P.name = 'none';
			SPM.Sess.U(j).P.h	= 0;
		end
		u = spm_get_ons(SPM,1);
		u = cat(2, u.u);
		U{i} = u(33:end,:);
	end
	U = cat(1, U{:});
end

function DCM = generateReducedModels (DCM, A, B, C, D)
	% Generate reduced models
	msize = cellfun(@size, {A, B, C, D}, 'UniformOutput', false);
	nelem = [0, cumsum(cellfun(@numel, {A, B, C, D}))];
	aMaybe = A == 2;
	bMaybe = B == 2;
	cMaybe = C == 2;
	dMaybe = D == 2;
	maybe = [aMaybe(:); bMaybe(:); cMaybe(:); dMaybe(:)]';
	if ~any(maybe)
		return
	end
	k     = sum(maybe);
	n     = 2^k;
	model = repmat([A(:); B(:); C(:); D(:)], 1, n);
	x     = (0:n-1) / n;
	model(maybe,:) = rem(floor(x .* 2.^(1:k)'),2);

	mdl = cell(1,4);
	for i=1:4
		mdl{i} = reshape(model(nelem(i)+1:nelem(i+1),:), [msize{i},n]);
		mdl{i} = num2cell(mdl{i}, 1:ndims(mdl{i})-1);
	end
	DCM = repmat(DCM,1,n);
	[DCM.a] = mdl{1}{:};
	[DCM.b] = mdl{2}{:};
	[DCM.c] = mdl{3}{:};
	[DCM.d] = mdl{4}{:};
	DCM = DCM(end:-1:1);
end

function model = getModelPermutations (coeff)
	maybe = coeff == 2;
	maybe = maybe(coeff ~= 0);
	k     = sum(maybe);
	n     = 2^k;
	x     = (0:n-1)' / n;
	model = true(n,length(maybe));
	maybe = find(maybe);
	for i=1:k
		model(:,maybe(i)) = logical(rem(floor(x .* 2.^i), 2));
	end
	model = model(end:-1:1,:);
end

function [data, X0] = readRegionData(results, regions, conditions, removeOtherConditions, eoptions, soptions)
	if isempty(conditions) || ~removeOtherConditions
		contrast = effectsOfInterest(results.designMatrix);
	else
		contrast = ni.glm.contrast.Contrast("effects of interest", "F", conditions);
	end
	data = extract(results, regions, ...
		extractionOptions=eoptions, ...
		summaryOptions=soptions, ...
		adjustContrast=contrast);
	X0 = data(1).nullSpace;
	data = arrayfun(@(x)x.adjusted(:,1), data, 'UniformOutput', false);
	data = cat(2, data{:});
end

function customizeEncoding (classInfo)
	classInfo.RootName = "DcmModel";
	classInfo.CapitalizeXmlNodeNames = true;
	classInfo.AfterDecoding = @afterDecoding;

	delete(classInfo.Property("region"));
	delete(classInfo.Property("condition"));
	setArrayProp(addProperty(classInfo, "region", Encoder=@regionEncoder, Decoder=@regionDecoder));
	setArrayProp(addProperty(classInfo, "condition", Encoder=@conditionEncoder, Decoder=@conditionDecoder));

	addProperty(classInfo, "effects", ClassName='struct', Encoder=@encodeEffects);

	classInfo.Property("modelType").SerializationMode = "attribute";
	classInfo.Property("statesPerRegion").SerializationMode = "attribute";
	classInfo.Property("centerInput").SerializationMode = "attribute";
	classInfo.Property("betweenSessionEffects").SerializationMode = "attribute";
	classInfo.Property("TE").SerializationMode = "attribute";
	classInfo.Property("removeOtherConditions").SerializationMode = "attribute";
end

function setArrayProp (prop)
	propName = prop.PropertyName;
	if ismissing(propName), propName = prop.SerializedName; end
	prop.SerializedName = propName + "s";
	prop.EncodeAsArray = true;
	prop.ArrayElementName = propName;
end

function value = encodeEffects (obj, ~, ~)
	value = struct;
	for i=1:length(obj.connection)
		if obj.connection(i).source ~= obj.connection(i).destination
			registerEffect(obj.connection(i).source, obj.connection(i).destination);
		end
	end
	for i=1:length(obj.effect)
		registerEffect(obj.effect(i).condition, obj.effect(i).region);
	end
	for i=1:length(obj.modulation)
		registerEffect(obj.modulation(i).source, obj.modulation(i).connection.source, obj.modulation(i).connection.destination);
	end

	function registerEffect (src, dst, dst2)
		if nargin == 3
			dst = dst.name + "->" + dst2.name;
		else
			dst = dst.name;
		end
		src = src.name;
		if isfield(value, src)
			value.(src) = [value.(src), dst];
		else
			value.(src) = dst;
		end
	end
end

function value = regionEncoder (obj, ~, encoder)
	value = obj.region;
	if encoder.Format == "json"
		s = string([obj.region.name; obj.region.originalName]);
		if any(s(1,:) ~= s(2,:))
			s = num2cell(s);
			value = struct(s{:});
		end
	end
end

function value = regionDecoder (value, ~)
	if isstring(value)
		value = ni.dcm.Region(value);
	elseif isstruct(value) && isscalar(value)
		fn = fieldnames(value);
		v = struct2cell(value);
		value = ni.dcm.Region(fn, v);
	end
end

function value = conditionEncoder (obj, ~, encoder)
	value = obj.condition;
	if encoder.Format == "json"
		s = string([obj.condition.name; obj.condition.originalName]);
		if any(s(1,:) ~= s(2,:))
			s = num2cell(s);
			value = struct(s{:});
		end
	end
end

function value = conditionDecoder (value, ~)
	if isstring(value)
		value = ni.dcm.Condition(value);
	elseif isstruct(value) && isscalar(value)
		fn = fieldnames(value);
		v = struct2cell(value);
		value = ni.dcm.Condition(fn, v);
	end
end

function obj = afterDecoding (obj, decoder)
	effects = getChildValue(decoder, "effects");
	assert(isscalar(effects) && isstruct(effects), 'EFFECTS must be a scalar struct.');
	regions = string([obj.region.name]);
	modulations = ni.dcm.Modulation.empty;
	src = string(fieldnames(effects));
	for i=1:length(src)
		dst = effects.(src(i));
		if any(regions == src(i))
			region = ni.dcm.Region(src(i));
			for j=1:length(dst)
				if contains(dst(j), "->")
					tmp = strtrim(split(dst(j), "->"));
					modulations(end+1) = ni.dcm.Modulation(region, ni.dcm.Connection(tmp(1), tmp(2))); %#ok<AGROW>
				else
					connect(obj, region, ni.dcm.Region(dst(j)));
				end
			end
		else
			condition = ni.dcm.Condition(src(i));
			for j=1:length(dst)
				if contains(dst(j), "->")
					tmp = strtrim(split(dst(j), "->"));
					modulations(end+1) = ni.dcm.Modulation(condition, ni.dcm.Connection(tmp(1), tmp(2))); %#ok<AGROW>
				else
					drive(obj, condition, ni.dcm.Region(dst(j)));
				end
			end
		end
	end
	for i=1:length(modulations)
		modulate(obj, modulations(i).source, modulations(i).connection);
	end
end

function errorString (pattern, varargin)
	str = arrayfun(@(varargin)sprintf(string(pattern), varargin{:}), varargin{:});
	error(join(str, newline));
end