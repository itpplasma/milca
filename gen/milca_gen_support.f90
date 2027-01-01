! Shared leaf-writing support for every MILCA generator.
! One emit path (primal, JVP/VJP and strict interval leaves) and one FortSym
! revision source: MILCA_FORTSYM_REVISION in CMakeLists.txt, delivered as the
! configured include file milca_fortsym_revision.inc.
module milca_gen_support
    use fortsym_expr, only: expr_t, sym
    use fortsym_products, only: jvp, vjp
    use fortsym_engine, only: engine_result_t
    use fortsym_engine_native, only: native_engine_t, make_native_engine
    use fortsym_string, only: str_t, str, chars
    use fortsym_kernel, only: kernel_spec_t, emit_kernel, emit_kernel_batch, batch_layout_t
    use fortgen_batch_layout, only: GROUP_INPUT, GROUP_OUTPUT
    use fortgen_string, only: fg_str => str
    use fortsym_optimize, only: program_cost
    use fortsym_kernel_ir, only: kernel_ir_t, lower_kernel_ir
    use fortsym_kernel_emit, only: kernel_emit_spec_t, emit_cuda_device_ir, TARGET_CUDA
    use fortsym_precision, only: PRECISION_REAL32, PRECISION_REAL64
    use fortsym_rigorous_emit, only: rigorous_kernel_spec_t, rigorous_runtime_t, &
                                     interval_runtime, emit_rigorous_kernel
    implicit none
    private
    include 'milca_fortsym_revision.inc'
    public :: fortsym_revision, emit_cuda, leaf_writer_t, batch_layout_t, GROUP_INPUT, GROUP_OUTPUT

    !> Writes one generated leaf module in the current FortSym context; the
    !> writer owns the output unit and the leaf conventions.
    type :: leaf_writer_t
        type(native_engine_t) :: engine
        type(rigorous_runtime_t) :: runtime
        character(:), allocatable :: generator
        integer :: unit = -1
        !> Simplify primal roots before emission (used by gen_debye_sphere).
        logical :: simplify_roots = .false.
        !> The header of the open module is being written, and whether it
        !> imports dp already. After it the leaves repeat neither.
        logical, private :: in_header = .false., has_kind = .false., in_module = .false.
        logical, private :: has_revision = .false.
    contains
        procedure :: open => writer_open
        procedure :: line => writer_line
        procedure :: close => writer_close
        procedure :: emit => writer_emit
        procedure :: emit_batch => writer_emit_batch
        procedure :: emit_grouped => writer_emit_grouped
    end type
contains
    subroutine writer_open(w, generator, path)
        class(leaf_writer_t), intent(inout) :: w
        character(*), intent(in) :: generator, path

        w%engine = make_native_engine()
        w%generator = generator
        w%runtime = interval_runtime('fortnum_interval', 'interval_t')
        w%runtime%sin = str('sin')
        w%runtime%cos = str('cos')
        w%runtime%abs = str('abs')
        w%runtime%sincos = str('sincos')
        w%runtime%exp = str('exp')
        open (newunit=w%unit, file=path, status='replace', action='write')
    end subroutine

    subroutine writer_line(w, text)
        class(leaf_writer_t), intent(inout) :: w
        character(*), intent(in) :: text

        if (index(text, 'revision') > 0) w%has_revision = .true.
        if (index(text, 'module ') == 1) then
            if (.not. w%has_revision) write (w%unit, '(a)') &
                '! FortSym revision: '//fortsym_revision
            w%has_revision = .false.
            w%in_header = .true.
            w%has_kind = .false.
            w%in_module = .false.
        end if
        if (w%in_header .and. index(text, 'dp => real64') > 0) w%has_kind = .true.
        if (w%in_header .and. adjustl(text) == 'implicit none') then
            if (.not. w%has_kind) write (w%unit, '(a)') &
                'use, intrinsic :: iso_fortran_env, only: dp => real64'
            write (w%unit, '(a)') text
            if (.not. w%has_kind) write (w%unit, '(a)') 'private :: dp'
            w%in_header = .false.
            w%in_module = .true.
        else
            write (w%unit, '(a)') text
        end if
    end subroutine

    subroutine writer_close(w)
        class(leaf_writer_t), intent(inout) :: w
        close (w%unit)
        w%unit = -1
    end subroutine

    !> Emit a floating leaf; optionally its JVP/VJP (ad), a strict interval
    !> twin (interval), only the interval leaf (rigorous), or an interval
    !> twin of the VJP (vjp_interval). quad emits a real(real128) floating
    !> leaf; the leaf module must use iso_fortran_env real128.
    recursive subroutine writer_emit(w, name, args, outputs, roots, ad, interval, &
                                     rigorous, vjp_interval, quad)
        class(leaf_writer_t), intent(inout) :: w
        character(*), intent(in) :: name, args(:), outputs(:)
        type(expr_t), intent(in) :: roots(:)
        logical, intent(in), optional :: ad, interval, rigorous, vjp_interval, quad
        type(expr_t), allocatable :: clean(:)
        type(engine_result_t) :: simplified
        type(kernel_spec_t) :: spec
        type(rigorous_kernel_spec_t) :: rspec
        type(str_t) :: source
        logical :: ok
        character(:), allocatable :: message
        integer :: j

        clean = roots
        if (w%simplify_roots) then
            do j = 1, size(roots)
                simplified = w%engine%simplify(roots(j))
                if (.not. simplified%ok) error stop chars(simplified%message)
                clean(j) = simplified%value
            end do
        end if
        if (flag(rigorous)) then
            rspec%name = str(name)
            rspec%generator = str(w%generator//'; FortSym '//fortsym_revision)
            rspec%runtime = w%runtime
            rspec%elemental_procedure = .true.
            allocate (rspec%args(size(args)), rspec%outputs(size(outputs)))
            do j = 1, size(args)
                rspec%args(j) = str(trim(args(j)))
            end do
            do j = 1, size(outputs)
                rspec%outputs(j) = str(trim(outputs(j)))
            end do
            source = emit_rigorous_kernel(clean, rspec, ok, message)
            if (.not. ok) error stop message
            write (w%unit, '(a)') chars(source)
            return
        end if
        spec%name = str(name)
        spec%generator = str(w%generator)
        spec%generator_revision = str(fortsym_revision)
        spec%regenerate_command = str(w%generator//' from pinned FortSym build')
        spec%pure_procedure = .true.
        spec%elemental_procedure = .true.
        spec%openmp_declare_target = .false.
        spec%openacc_routine_seq = .false.
        spec%module_member = w%in_module
        if (flag(quad)) spec%scalar_type = str('real(real128)')
        allocate (spec%args(size(args)), spec%outputs(size(outputs)))
        do j = 1, size(args)
            spec%args(j) = str(trim(args(j)))
        end do
        do j = 1, size(outputs)
            spec%outputs(j) = str(trim(outputs(j)))
        end do
        source = emit_kernel(clean, spec, ok, message=message)
        if (.not. ok) error stop message
        write (w%unit, '(a)') chars(source)
        if (flag(ad)) call emit_derivatives(w, name, args, outputs, clean, &
                                            flag(vjp_interval))
        if (flag(interval)) call w%emit(name//'_interval', args, outputs, roots, &
                                        rigorous=.true.)
    end subroutine

    !> Write the leaf to a CUDA header in single and double precision, as <name>_f32 and
    !> <name>_f64.
    subroutine emit_cuda(unit, generator, name, args, outputs, roots)
        integer, intent(in) :: unit
        character(*), intent(in) :: generator, name, args(:), outputs(:)
        type(expr_t), intent(in) :: roots(:)
        type(kernel_ir_t) :: ir
        type(kernel_emit_spec_t) :: spec
        character(:), allocatable :: message, source
        logical :: ok
        integer :: j, k

        call lower_kernel_ir(roots, ir, ok, message)
        if (.not. ok) error stop message
        spec%target = TARGET_CUDA
        spec%generator = str(generator)
        spec%generator_revision = str(fortsym_revision)
        spec%regenerate_command = str(generator//' from pinned FortSym build')
        allocate (spec%args(size(args)), spec%outputs(size(outputs)))
        do j = 1, size(args)
            spec%args(j) = str(trim(args(j)))
        end do
        do j = 1, size(outputs)
            spec%outputs(j) = str(trim(outputs(j)))
        end do
        do k = 1, 2
            spec%name = str(name//merge('_f32', '_f64', k == 1))
            spec%precision = merge(PRECISION_REAL32, PRECISION_REAL64, k == 1)
            source = chars(emit_cuda_device_ir(ir, spec, ok, message))
            if (.not. ok) error stop message
            j = verify(source, new_line('a'), back=.true.)
            write (unit, '(a)') source(:j)
        end do
    end subroutine

    !> Emit `<name>_batch_mod` with `<name>_batch(batch_n, varying..., outputs...,
    !> uniforms...)` over rank-one arrays; `uniform` names the arguments that
    !> are scalars across the batch. The loop evaluates the leaf's statements
    !> in place, so no call is left in it. The kernel opens no thread team:
    !> the consumer calls it from inside an element-parallel region, so
    !> threading stays at the element level.
    subroutine writer_emit_batch(w, name, args, outputs, roots, uniform, precision)
        class(leaf_writer_t), intent(inout) :: w
        character(*), intent(in) :: name, args(:), outputs(:), uniform(:)
        integer, intent(in), optional :: precision
        type(expr_t), intent(in) :: roots(:)
        type(batch_layout_t) :: layout
        integer :: j, g, n_groups

        n_groups = size(outputs) + count([(.not. any(uniform == args(j)), &
            j = 1, size(args))])
        allocate (layout%names(n_groups), layout%roles(n_groups), layout%widths(n_groups))
        allocate (layout%arg_group(size(args)), layout%arg_column(size(args)), &
            layout%output_group(size(outputs)), layout%output_column(size(outputs)))
        layout%widths = 0
        layout%arg_group = 0
        layout%arg_column = 1
        layout%output_column = 1
        g = 0
        do j = 1, size(args)
            if (any(uniform == args(j))) cycle
            g = g + 1
            layout%names(g) = fg_str(trim(args(j)))
            layout%roles(g) = GROUP_INPUT
            layout%arg_group(j) = g
        end do
        do j = 1, size(outputs)
            g = g + 1
            layout%names(g) = fg_str(trim(outputs(j)))
            layout%roles(g) = GROUP_OUTPUT
            layout%output_group(j) = g
        end do
        call w%emit_grouped(name, args, outputs, roots, layout, precision, &
            module_name=name//'_batch_mod')
    end subroutine

    !> Emit `<name>_batch(batch_n, groups..., uniforms...)` over the group
    !> arrays of `layout`, one row per point, with the leaf's statements in
    !> the loop (FortSym emit_kernel_batch). Inside a module when
    !> `module_name` is given, otherwise as a module procedure of the open
    !> leaf module.
    subroutine writer_emit_grouped(w, name, args, outputs, roots, layout, precision, &
                                   module_name)
        class(leaf_writer_t), intent(inout) :: w
        character(*), intent(in) :: name, args(:), outputs(:)
        type(expr_t), intent(in) :: roots(:)
        type(batch_layout_t), intent(in) :: layout
        integer, intent(in), optional :: precision
        character(*), intent(in), optional :: module_name
        type(kernel_spec_t) :: spec
        type(str_t) :: source
        logical :: ok
        character(:), allocatable :: message
        integer :: j

        spec%name = str(name)
        spec%generator = str(w%generator)
        spec%generator_revision = str(fortsym_revision)
        spec%regenerate_command = str(w%generator//' from pinned FortSym build')
        spec%pure_procedure = .true.
        if (present(precision)) spec%precision = precision
        if (present(module_name)) spec%module_name = str(module_name)
        allocate (spec%args(size(args)), spec%outputs(size(outputs)))
        do j = 1, size(args)
            spec%args(j) = str(trim(args(j)))
        end do
        do j = 1, size(outputs)
            spec%outputs(j) = str(trim(outputs(j)))
        end do
        source = emit_kernel_batch(roots, spec, layout, ok, message)
        if (.not. ok) error stop message
        write (w%unit, '(a)') chars(source)
    end subroutine

    recursive subroutine emit_derivatives(w, name, args, outputs, roots, &
                                          vjp_interval)
        class(leaf_writer_t), intent(inout) :: w
        character(*), intent(in) :: name, args(:), outputs(:)
        type(expr_t), intent(in) :: roots(:)
        logical, intent(in) :: vjp_interval
        type(expr_t), allocatable :: variables(:), directions(:), weights(:)
        type(expr_t), allocatable :: derivative_roots(:)
        character(32), allocatable :: tangent_args(:), tangent_outputs(:)
        character(32), allocatable :: adjoint_args(:), adjoint_outputs(:)
        integer :: j, n, m

        n = size(args)
        m = size(outputs)
        allocate (variables(n), directions(n), weights(m))
        allocate (tangent_args(2*n), tangent_outputs(m))
        allocate (adjoint_args(n + m), adjoint_outputs(n))
        do j = 1, n
            variables(j) = sym(trim(args(j)))
            directions(j) = sym('d'//trim(args(j)))
            tangent_args(j) = args(j)
            tangent_args(n + j) = 'd'//trim(args(j))
            adjoint_args(j) = args(j)
            adjoint_outputs(j) = 'g'//trim(args(j))
        end do
        do j = 1, m
            weights(j) = sym('b'//trim(outputs(j)))
            tangent_outputs(j) = 'd'//trim(outputs(j))
            adjoint_args(n + j) = 'b'//trim(outputs(j))
        end do
        derivative_roots = jvp(roots, variables, directions)
        call simplify_all(w, derivative_roots)
        call w%emit(name//'_jvp', tangent_args, tangent_outputs, derivative_roots)
        derivative_roots = vjp(roots, variables, weights)
        call simplify_all(w, derivative_roots)
        call w%emit(name//'_vjp', adjoint_args, adjoint_outputs, derivative_roots)
        if (vjp_interval) call w%emit(name//'_vjp_interval', adjoint_args, &
                                      adjoint_outputs, derivative_roots, &
                                      rigorous=.true.)
    end subroutine

    !> The simplified roots, unless the kernel of the roots as they are is
    !> cheaper: simplification may expand a product of sums.
    subroutine simplify_all(w, roots)
        class(leaf_writer_t), intent(inout) :: w
        type(expr_t), intent(inout) :: roots(:)
        type(engine_result_t) :: simplified
        type(expr_t) :: raw(size(roots))
        integer :: j

        raw = roots
        do j = 1, size(roots)
            simplified = w%engine%simplify(roots(j))
            if (.not. simplified%ok) error stop chars(simplified%message)
            roots(j) = simplified%value
        end do
        if (program_cost(raw) < program_cost(roots)) roots = raw
    end subroutine

    pure logical function flag(value)
        logical, intent(in), optional :: value
        flag = .false.
        if (present(value)) flag = value
    end function
end module milca_gen_support
