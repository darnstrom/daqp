classdef daqp< handle
    properties (Constant, Access = private)
        DAQP_UPDATE_UNCONSTRAINED = int32(64);
        DAQP_UPDATE_ELIMINATE = int32(128);
    end
    properties (SetAccess = immutable, Hidden = true)
        work_ptr;
        isdouble;
    end
    properties(SetAccess = protected)
        n = 0; m = 0; ms = 0
        has_solved = false
        H; f;
        A; bupper; blower; sense;
        break_points;
    end

    methods(Static)
        function [x,fval,exitflag,info] = quadprog(H,f,A,bupper,blower,sense,primal_start,dual_start)
            if nargin < 7, primal_start = []; end
            if nargin < 8, dual_start = []; end
            d = daqp();
            init_mask = bitor(daqp.DAQP_UPDATE_UNCONSTRAINED, ...
                              daqp.DAQP_UPDATE_ELIMINATE);
            [exitflag,setup_time] = d.setup(H,f,A,bupper,blower,sense,[],0,...
                primal_start,dual_start,init_mask);
            if(exitflag <0)
                x = [];fval=[];info=[];
                return;
            end
            [x,fval,exitflag,info] = d.solve();
            info.setup_time = setup_time;
        end

        function [x,fval,exitflag,info] = linprog(f,A,bupper,blower,sense,primal_start,dual_start)
            if nargin < 6, primal_start = []; end
            if nargin < 7, dual_start = []; end
            d = daqp();
            [exitflag,setup_time] = d.setup([],f,A,bupper,blower,sense,[],0,...
                primal_start,dual_start,daqp.DAQP_UPDATE_ELIMINATE);
            if(exitflag <0)
                x = [];fval=[];info=[];
                return;
            end
            settings = d.settings;
            settings.eps_prox = 1;
            settings.eta_prox = -1;
            daqpmex('set_settings', d.work_ptr, settings);
            [x,fval,exitflag,info] = d.solve();
            info.setup_time = setup_time;
        end

        function [x,fval,exitflag,info] = avi(H,f,A,bupper,blower,sense,primal_start,dual_start)
            if nargin < 7, primal_start = []; end
            if nargin < 8, dual_start = []; end
            d = daqp();
            [exitflag,setup_time] = d.setup(H,f,A,bupper,blower,sense,[],1,...
                primal_start,dual_start,daqp.DAQP_UPDATE_ELIMINATE);
            if(exitflag <0)
                x = [];fval=[];info=[];
                return;
            end
            [x,fval,exitflag,info] = d.solve();
            info.setup_time = setup_time;
        end

        function [x,es,exitflag,info] = hidaqp(As,bus,bls)
            nh = length(As);
            A = [];
            bu = [];
            bl = [];
            break_points=[0];
            m = 0;
            for i = 1:nh
                m = m+size(As{i},1);
                A =  [A;As{i}];
                bu = [bu;bus{i}];
                bl = [bl;bls{i}];
                break_points = [break_points;m];
            end
            sense = zeros(m,1,'int32');
            d = daqp();
            d.setup([],[],A,bu,bl,sense,break_points,0,[],[],...
                daqp.DAQP_UPDATE_ELIMINATE);
            [x,fval,exitflag, info] = d.solve();
            es = {};
            for i = 1:nh
                etot = zeros(size(As{i},1),1);
                Ax = As{i}*x;
                eu = Ax-bus{i};
                el = Ax-bls{i};
                soft_upper = eu>0;
                soft_lower = el<0;
                etot(soft_upper) = eu(soft_upper);
                etot(soft_lower) = el(soft_lower);
                es{end+1} = etot;
            end
        end
    end

    methods
        % Constructor (Create C workspace)
        function this = daqp(varargin)
            this.work_ptr= daqpmex('new', varargin{:});
            daqpmex('set_default_settings', this.work_ptr);
            this.isdouble = daqpmex('isdouble');
        end

        %% Destructor (Free C workspace)
        function delete(this)
            daqpmex('delete', this.work_ptr);
        end

        function [x,fval,exitflag,info] = solve(this)
            [x,fval,exitflag,info] = daqpmex('solve', this.work_ptr,...
                this.H,this.f,this.A,this.bupper,this.blower,this.sense,this.break_points);
            this.has_solved = true;
        end
        function [exitflag,setup_time] = setup(this,H,f,A,bupper,blower,sense,break_points,problem_type,primal_start,dual_start,init_mask)
            if(nargin < 8)
                break_points = [];
            end
            if(nargin < 9)
                problem_type = 0;
            end
            if(nargin < 10)
                primal_start = [];
            end
            if(nargin < 11)
                dual_start = [];
            end
            if(nargin < 12)
                init_mask = int32(0);
            end

            % TODO Check validity
            % TODO match double/single with c_float...
            this.n = length(f);
            this.m = length(bupper);
            this.ms = this.m-size(A,1);
            if(this.isdouble)
                this.H = double(H);
                this.f = double(f);
                this.A = double(A'); % col.major => row.major
                this.bupper = double(bupper);
                this.blower = double(blower);
            else
                this.H = single(H);
                this.f = single(f);
                this.A = single(A'); % col.major => row.major
                this.bupper = single(bupper);
                this.blower = single(blower);
            end
            if problem_type == 1 % AVI
                this.H = this.H' % col.major => row.major
            end
            this.sense = int32(sense);
            this.has_solved = false;
            this.break_points= int32(break_points);
            [exitflag,setup_time] = daqpmex('setup', this.work_ptr,this.H,this.f,...
                this.A,this.bupper,this.blower,this.sense,this.break_points,int32(problem_type),...
                primal_start,dual_start,init_mask);
        end

        function settings = settings(this,varargin)
            settings = daqpmex('get_settings',this.work_ptr);
            if(length(varargin)==0) % No arguments => return current settings
                return
            end
            if(length(varargin)==1)
                if(isstruct(varargin{1})) % If struct as input treat it as new settings
                    new_settings = varargin{1};
                else
                    if(isstr(varargin{1})&& strcmp(varargin{1},'default')) % set/return default settings
                        daqpmex('set_default_settings', this.work_ptr);
                        settings = daqpmex('get_settings', this.work_ptr);
                        return
                    else return % 1 arguments but not struct nor string
                    end
                end
            else
                new_settings = struct(varargin{:});
            end
            fn= fieldnames(new_settings);
            for k=1:numel(fn)
                if(isfield(settings,fn{k}) && isscalar(new_settings.(fn{k})))
                    settings = setfield(settings,fn{k},cast(new_settings.(fn{k}),class(settings.(fn{k}))));
                else
                    fprintf('Unable to set field %s\n',fn{k});
                    % Invalid field and/or value
                end
            end
            daqpmex('set_settings', this.work_ptr, settings);
        end

        function soft_weights(this,rho_l,rho_u,w_l,w_u)
            % Weights of the soft constraints, one element per constraint
            % ([] leaves that weight at settings.rho_soft/settings.w_soft)
            if nargin < 3, rho_u = []; end
            if nargin < 4, w_l = []; end
            if nargin < 5, w_u = []; end
            daqpmex('set_soft_weights', this.work_ptr, rho_l,rho_u,w_l,w_u);
        end

        function soften_constraints(this,ids)
            this.sense(ids) = this.sense(ids)+8;
            % TODO: update workspace
            this
        end
        function exitflag = update(this,H,f,A,bupper,blower,sense)
            if(~isempty(H) && isempty(this.H)) % LP -> QP requires a new setup
                error('daqp:unsupported','H cannot be introduced by update. Call setup instead.');
            end
            update_mask = int32(0);
            if(size(H,1)==this.n && size(H,2) == this.n)
                this.H = H;
                update_mask = update_mask+1;
            end
            if(size(A,1)==(this.m-this.ms) && size(A,2) == this.n)
                this.A = A'; % col.major => row.major
                update_mask = update_mask+2;
            end
            if(length(f)==this.n)
                this.f = f;
                update_mask = update_mask+4;
            end
            if(length(bupper)==this.m && length(blower)==this.m)
                this.bupper = bupper;
                this.blower = blower;
                update_mask = update_mask+8;
            end
            if(length(sense)==this.m)
                this.sense = int32(sense);
                update_mask = update_mask+16;
            end
            structural_update = bitand(update_mask,int32(3)) ~= 0;
            reuse_sense = structural_update && isempty(sense) && this.has_solved;
            if structural_update && isempty(sense) && ~this.has_solved
                update_mask = bitor(update_mask,int32(16));
            end
            exitflag = daqpmex('update', this.work_ptr,...
                this.H,this.f,this.A,this.bupper,this.blower,this.sense,...
                update_mask,reuse_sense);
        end
        function codegen(this,varargin)
            if(length(varargin)<1 || ~ischar(varargin{1}))
                fname='workspace';
            else
                fname=varargin{1};
            end
            if(length(varargin)<2 || ~ischar(varargin{2}))
                dir='';
            else
                dir=varargin{2};
            end
            if(length(varargin)<3 || ~ischar(varargin{3}))
                prefix='daqp_';
            else
                prefix=varargin{3};
            end
            daqpmex('codegen', this.work_ptr,fname,dir,prefix);
        end
    end
end
