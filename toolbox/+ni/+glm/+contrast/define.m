function C = define (varargin)
	%NI.GLM.CONTRAST.DEFINE     Define contrasts
	%
	%  C = NI.GLM.CONTRAST.DEFINE(STR) defines a set of contrasts based on the
	%  strings passed in STR, and returns the contrasts in C. STR may be a
	%  character array, a cell array of characters, or a string array. Each
	%  string defines one contrast (see syntax below). The name of the
	%  contrast will be STR
	%
	%  C = NI.GLM.CONTRAST.DEFINE(NAME, STR) allows to specify a name for
	%  the contrast. STR is a string or a scalar structure defining the
	%  contrast (see syntax below).
	%
	%  C = NI.GLM.CONTRAST.DEFINE(NAME, STR, NAME, STR, ...) defines
	%  multiple contrasts.
	%
	%  C = NI.GLM.CONTRAST.DEFINE(DEF) defines a set of contrasts based on
	%  the scalar structure DEF. Each field in DEF defines a contrast: the
	%  contrast name will be the name of the field, while its value will
	%  define the contrast. The value of each field must be either a string
	%  or a scalar structure.
	%
	%  When defining a contrast as a string, you use the following syntax.
	%
	%  T contrasts can be defined as a series of condition names separated by
	%  plus or minus signs, e.g. "active - rest", or "a + b - c - d". Spaces
	%  are ignored.
	%
	%  F contrasts with multiple rows can be defined by separating rows
	%  through semicolons, e.g. "a - b; c - b", or "a ; b", or simply "a;" to
	%  define an F contrast with a single row.
	%
	%  Conjunctions can be defined by specifying other contrast names
	%  separated by & (for "conjunction null" or AND conjunctions) or |
	%  (for "global null" or OR conjunctions). Note that the contrast names
	%  must correspond to other contrasts defined in the same call.
	%
	%  When defining a contrast as a scalar structure, each field of the
	%  structure defines the name of a predictor, and the value of each
	%  field the corresponding weight(s). Assigning a single value to each
	%  predictor will result into a T contrast, while assigning multiple
	%  values will result into an F contrast with the corresponding number
	%  of rows. You can force an F contrast with one row by specifying a
	%  'type' field with a value of 'F'.
	%
	%  Example where the GLM has four predictors called 'A', 'B', 'C', and 'D':
	%      ni.glm.contrast.define('anyeffect', 'A;B;C;D', ...
	%                             'AminusB', 'A-B', ...
	%                             'CminusD', 'C-D', ...
	%                             'Conjunction', 'AminusB & CminusD')

	if nargin == 1
		if isa(varargin{1}, 'ni.glm.contrast.BaseContrast')
			C = fromContrast(varargin{1});
		elseif isstruct(varargin{1})
			C = fromScalarStruct(varargin{1});
		else
			C = fromStrings(varargin{1});
		end
	else
		C = fromNameValuePairs(varargin{:});
	end
end

function C = fromContrast (C)
	for i=1:numel(C)
		if isConjunction(C(i))
			C(i) = conjunction(C(i).contrast, C(i).conjunctionType, name=C(i).name);
		else
			C(i) = ni.glm.contrast.Contrast(C(i).name, C(i).type, C(i).predictor, C(i).weight);
		end
	end
end

function C = fromScalarStruct (def)
	arguments
		def(1,1)	struct
	end

	fn = [fieldnames(def), struct2cell(def)]';
	C = fromNameValuePairs(fn{:});
end

function C = fromStrings (def)
	arguments
		def(1,:)	string {mustBeNonzeroLengthText}
	end

	C = ni.glm.contrast.Contrast.empty;
	for i=1:length(def)
		C = addContrastAsString(C, string(missing), def(i));
	end
end

function C = fromNameValuePairs (name, def)
	arguments (Repeating)
		name(1,1)	string {mustBeNonzeroLengthText}
		def
	end

	C = ni.glm.contrast.Contrast.empty;
	conj = false(size(def));
	for i=1:length(def)
		if isstruct(def{i})
			C = addContrastAsStructure(C, name{i}, def{i});
		else
			[C, conj(i)] = addContrastAsString(C, name{i}, def{i});
		end
	end
	for i=find(conj)
		C = addConjunction(C, name{i}, def{i});
	end
end

function C = addContrastAsStructure (C, name, contents)
	arguments
		C(1,:)			ni.glm.contrast.BaseContrast
		name(1,1)		string {mustBeNonzeroLengthText}
		contents(1,1)	struct
	end

	if isfield(contents, 'type')
		type = contents.type;
		assert(isequal(type,'F') || isequal(type,'T'), 'Contrast type must be F or T.');
		type = string(type);
		contents = rmfield(contents, 'type');
	else
		type = string(missing);
	end

	predictor = string(fieldnames(contents));
	weight = arrayfun(@(x)contents.(x), predictor, 'UniformOutput', false);
	try
		weight = cat(1, weight{:})';
	catch
		error('Predictor weights have incompatible sizes.');
	end
	mustBeNumeric(weight);
	mustBeReal(weight);
	if ismissing(type)
		if size(weight,1) == 1
			type = "T";
		else
			type = "F";
		end
	end

	C(end+1) = ni.glm.contrast.Contrast(name, type, predictor, weight);
end

function [C, conj] = addContrastAsString (C, name, str)
	arguments
		C(1,:)		ni.glm.contrast.BaseContrast
		name(1,1)	string
		str(1,1)	string {mustBeNonzeroLengthText}
	end

	conj = contains(str, "&") || contains(str, "|");
	if conj
		return
	end

	row = split(str, ";");
	isf = any(row == "") || ~isscalar(row);
	row(row == "") = [];
	if isempty(row)
		error('Invalid sequence of operators in contrast string.');
	end
	str = strings(size(row));
	c = cell(size(row));
	w = c;
	for i=1:length(row)
		[str(i),c{i},w{i}] = contrastRow(row(i));
	end
	if isf
		cc = c{1};
		for i=2:length(c)
			cc = union(cc, c{i});
		end
		W = zeros(length(c), length(c{1}));
		for i=1:length(c)
			[ex,j] = ismember(cc, c{i});
			W(i,ex) = w{i}(j(ex));
		end
		if ismissing(name)
			name = join(str,";");
		end
		C(end+1) = ni.glm.contrast.Contrast(name, "F", cc, W);
	else
		if ismissing(name)
			name = str;
		end
		C(end+1) = ni.glm.contrast.Contrast(name, "T", c{1}, w{1});
	end
end

function [str, c, w] = contrastRow (str)
	[c, sign] = split(str, ["+","-"]);
	c = strtrim(c');
	if isempty(sign)
		str = c;
	else
		str = join(c(1:end-1) + sign', "") + c(end);
		if startsWith(str, "+")
			str = extractAfter(str, 1);
		end
	end
	if c(1) == ""
		c(1) = [];
	else
		sign = ["+"; sign];
	end
	if any(c == "")
		error('Invalid sequence of operators in contrast string.');
	end
	sign = sign' == "+";

	% Compute weights
	w = double(sign) * 2 - 1;

	% Collapse repeated labels
	[c,~,j] = unique(c);
	w = accumarray(j, w)';

	% Compute weight so that each row sum to 1 or -1 or 0
	pos = w > 0;
	neg = w < 0;
	w(pos) =  w(pos) ./ sum(w(pos));
	w(neg) = -w(neg) ./ sum(w(neg));
end

function C = addConjunction (C, name, str)
	arguments
		C(1,:)		ni.glm.contrast.BaseContrast
		name(1,1)	string
		str(1,1)	string {mustBeNonzeroLengthText}
	end

	if contains(str, "&")
		type = ni.glm.contrast.ConjunctionType.And;
		c = split(str, "&");
	else
		type = ni.glm.contrast.ConjunctionType.Or;
		c = split(str, "|");
	end

	c = strtrim(c);
	[ex, j] = ismember(c, string([C.name]));
	if ~all(ex)
		error('Invalid contrast name in conjunction.');
	end
	C(end+1) = conjunction(C(j), type, 'name', name);
end

