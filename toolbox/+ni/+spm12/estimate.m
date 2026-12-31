function SPMr = estimate (SPM, where)
	arguments
		SPM(1,:)		struct
		where(1,:)		string = string.empty
	end

	cwd = pwd;
	clnp = onCleanup(@()cd(cwd));
	spm_get_defaults('stats.resmem', 1);
	SPMr = cell(size(SPM));
	for i=1:length(SPM)
		if length(where) >= i && ~ismissing(where(i))
			SPM(i).swd = char(io.abspath(where(i)));
		elseif ~isfield(SPM, 'swd') || ~ischar(SPM(i).swd) || ~isfolder(SPM(i).swd)
			SPM(i).swd = tempname;
		end
		io.mkdir(SPM(i).swd);
		removePreviousResults(SPM(i).swd);
		try
			SPMr{i} = spm_spm(SPM(i));
		catch err
			if startsWith(err.message, 'Please check your data')
				warning(err.message);
			else
				rethrow(err);
			end
		end
	end
	SPMr = [SPMr{:}];
end

function removePreviousResults (swd)
	files = {'^mask\..{3}$','^ResMS\..{3}$','^RPV\..{3}$',...
		'^beta_.{4}\..{3}$','^con_.{4}\..{3}$','^ResI_.{4}\..{3}$',...
		'^ess_.{4}\..{3}$', '^spm\w{1}_.{4}\..{3}$'};
	for i = 1:numel(files)
		j = cellstr(spm_select('FPList', swd, files{i}));
		for k = 1:numel(j)
			spm_unlink(j{k});
		end
	end
end