function SPMs2 = save (SPMs, where)
	arguments
		SPMs(1,:)		struct
		where(1,:)		string = string.empty
	end

	fmts = spm_get_defaults('mat.format');
	cwd = pwd;
	tmp = tempdir;

	SPMs2 = cell(size(SPMs));
	for i=1:length(SPMs)
		SPM = SPMs(i);
		if length(where) >= i && ~ismissing(where(i))
			SPM.swd = char(io.abspath(where));
		elseif ~isfield(SPM, 'swd')
			SPM.swd = cwd;
		end
		io.mkdir(SPM.swd);
		s = whos('SPM');
		if s.bytes > 2147483647
			fmt = '-v7.3';
		else
			fmt = fmts;
		end
		tmpSPM = fullfile(tmp, 'SPM.mat');
		save(tmpSPM, 'SPM', fmt);
		movefile(tmpSPM, fullfile(SPM.swd, 'SPM.mat'));
		SPMs2{i} = SPM;
	end

	try %#ok<TRYNC> 
		SPMs2 = [SPMs2{:}];
	end
end