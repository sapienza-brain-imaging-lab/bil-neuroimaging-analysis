classdef Results < ni.types.Results & matlab.mixin.Copyable & mixin.serializable & mixin.comparable
	properties (GetAccess = protected, SetAccess = private, Transient)
		prResults			ni.results.Results
		prContrasts			ni.reference.results.Contrast
	end

	methods
		function this = Results (file, fileName)
			arguments
				file
				fileName(1,1)		string = string(missing)
			end

			if nargin == 1 && ( ...
					isa(file, 'ni.reference.results.Results') || ...
					isa(file, 'ni.results.Results'))
				R = file;
				if isempty(R)
					this(:) = [];
				else
					this.directory = R(1).directory;
					this.fileName = R(1).fileName;
					for i=2:numel(R)
						this(i) = copy(this(1)); %#ok<AGROW>
						this(i).directory = R(i).directory; %#ok<AGROW>
						this(i).fileName = R(i).fileName; %#ok<AGROW>
					end
					if isa(R, 'ni.reference.results.Results')
						[this.prResults] = R.prResults;
					else
						[this.prResults] = R;
					end
				end
			else
				file = mustBeNonZeroLengthString(file);
				if ~ismissing(fileName)
					file = fullfile(file, fileName);
				end
				if isempty(file)
					this(:) = [];
				else
					setupFile(this, file(1));
					for i=2:numel(file)
						this(i) = copy(this(1)); %#ok<AGROW>
						setupFile(this(i), file(i));
					end
				end
			end
		end

		function C = getContrasts (this)
			for i=1:numel(this)
				if isempty(this(i).prContrasts)
					loadContrasts(this(i));
				end
			end
			C = [this.prContrasts];
		end
	end

	methods (Access = protected)
		function R = onGetResults (this)
			for i=1:numel(this)
				if isempty(this(i).prResults)
					loadResults(this(i));
				end
			end
			R = [this.prResults];
		end

		function this = onGetReference (this)
		end

		function onFlush (this)
			for i=1:numel(this)
				this(i).prResults(:) = [];
			end
		end
	end

	methods (Access = private)
		function setupFile (this, file)
			[p,f,e] = fileparts(io.abspath(file));
			if f == "SPM" && e == ".mat"
				this.directory = p;
				this.fileName = "SPM.mat";
			elseif endsWith(file, "_glm.mat")
				this.directory = p;
				this.fileName = extractBefore(f, "_glm");
			elseif endsWith(file, "_glm")
				this.directory = p;
				this.fileName = extractBefore(f, "_glm");
			else
				this.directory = p;
				this.fileName = f;
			end
		end

		function loadResults (this)
			f = fullfile(this.directory, this.fileName);
			this.prResults = ni.load.results(f);
		end

		function loadContrasts (this)
			R = getResults(this);
			this.prContrasts = getReference(R.contrast);
		end
	end

	methods (Access = protected)
		function e = compareObjects (this, that)
			e = string([this.directory]) == string([that.directory]) ...
				& string([this.fileName]) == string([that.fileName]);
		end
	end

	properties (Access = private, Constant)
		customizeEncoding = @customizeEncoding
	end
end

function customizeEncoding (classInfo)
	classInfo.AfterDecoding = @afterDecoding;
end

function this = afterDecoding (this, ~)
	this.prResults(:) = [];
end

function str = mustBeNonZeroLengthString (str)
	arguments
		str(1,:)	string {mustBeNonzeroLengthText}
	end
end
