function [S,W] = fastICA(X, N, options)
	%Fast-ICA algorithm (Aapo Hyvarinen "Fast and Robust Fixed-Point Algorithms for Independent Component Analysis")
	%
	% [S,W]=fastICA(X,k)
	%    X: [NxM] data matrix (each row is an M-dimensional observation vector)
	%    k: number of independent components (<= M, default: M)
	%    S: [Nxk] independent components
	%    W: [Mxk] mixing matrix
	%        X = S * inv(W)
	%        S = X * W
	%
	% [S,W]=fastICA(X,k, parameter_name,parameter_value, ...)
	%    'method' : choice of contrast function:
	%               'tanh' (G1; default)
	%               'gauss' (G2)
	%               'pow3' (G3)
	%    'whiten' : (1/0) apply pre-whitening to columns of X (default: 1)
	%    'mu'     : (0-1) stabilization factor step size (default: 1)
	%    'maxiter': maximum number of itereations (default: 1e3)
	%

	% Code adapted from CONN Toolbox 21.a (https://web.conn-toolbox.org)
	% alfnie@gmail.com

	arguments
		X(:,:)						double {mustBeReal, mustBeFinite}
		N(1,1)						double {mustBeInteger, mustBePositive} = size(X,2)
		options.method(1,1)			string {mustBeMember(options.method, ["tanh","gauss","pow3"])} = "tanh"
		options.center(1,1)			logical = true
		options.whiten(1,1)			logical = true
		options.mu(1,1)				double {mustBeReal, mustBeNonnegative, mustBeLessThanOrEqual(options.mu,1)} = 1
		options.maxiter(1,1)		double {mustBeInteger, mustBePositive} = 1e3
		options.miniter(1,1)		double {mustBeInteger, mustBePositive} = 1e1
		options.maxchange(1,1)		double {mustBePositive} = 1e-8
		options.decreasemuat(1,1)	double {mustBeReal, mustBeNonnegative, mustBeLessThanOrEqual(options.decreasemuat,1)} = .75
		options.rndseed(1,1)		logical = false
	end

	X = X';
	[Nd,Ns]=size(X); % columns are samples
	mustBeLessThanOrEqual(N, Nd);

	if options.center
		mX = mean(X,2);
		X = X - mX;
	else
		mX = zeros(Nd,1);
	end

	if options.whiten
		[Q,D]=eig(X*X'/(Ns-1));
		iD=diag(1./sqrt(diag(D)));
		X=iD*Q'*X;
	end

	W=zeros(N,Nd);

	P=0;
	if ~options.rndseed
		rng(0, "twister");
	end
	for n=1:N
		wbak = nan;
		w = randn(Nd,1);
		if n>1
			w = w-P'*(P*w);
		end
		w = w/max(eps,sqrt(sum(w.^2)));
		if n<Nd
			for niter=1:options.maxiter
				wx=w'*X;
				switch(options.method)
					case 'tanh'
						gwx=tanh(wx);
						dgwx=Ns-sum(gwx.^2);
					case 'pow3'
						gwx=(wx).^3;
						dgwx=3*Ns;
					case 'gauss'
						wx2=wx.^2;
						expwx2=exp(-wx2/2);
						gwx=wx.*expwx2;
						dgwx=sum((1-wx2).*expwx2);
				end
				if options.mu==1
					w = (X*gwx' - dgwx*w)/Ns;
				else
					beta = wx*gwx';
					w = (options.mu*(X*gwx') + ((1-options.mu)*beta - dgwx)*w)/Ns;
				end
				if n>1
					w = w-P'*(P*w);
				end
				w = w/max(eps,sqrt(sum(w.^2)));
				if niter > options.miniter && min(max(abs(wbak-w)), max(abs(wbak+w))) < options.maxchange
					break;
				end
				wbak=w;
				if niter == ceil(options.maxiter*options.decreasemuat)
					options.mu=max(.1,options.mu/2);
				end
			end
		end
		W(n,:)=w';
		P=W(1:n,:);
	end
	S=W*X;

	if options.whiten
		W=W*iD*Q';
	end
	if options.center
		S = S + W*mX;
	end
	W = W';
	S = S';
end



