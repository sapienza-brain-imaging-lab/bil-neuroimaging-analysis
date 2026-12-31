function R = results (varargin)
	if nargin == 1 && isa(varargin{1}, 'ni.results.Results')
		R = varargin{1};
	elseif nargin == 1 && isstruct(varargin{1}) && isscalar(varargin{1})
		R = ni.spm12.results(varargin{1});
	elseif nargin && (ischar(varargin{1}) || iscellstr(varargin{1}) || isstring(varargin{1}))
		if nargin > 1
			varargin{1} = fullfile(varargin{:});
		end
		fileName = string(varargin{1});
		R = ni.results.Results.empty;
		for i=1:numel(fileName)
			if isfolder(fileName(i))
				R(i) = ni.spm12.results.load(fileName(i));
			else
				[p,f,e] = fileparts(fileName(i));
				if f == "SPM" && e == ".mat"
					R(i) = ni.spm12.results.load(p);
				else
					R(i) = ni.results.internal.ResultsIo.load(fileName(i));
				end
			end
		end
	else
		R = ni.results.Results.empty;
	end
end
