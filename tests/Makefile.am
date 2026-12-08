# tests/Makefile.am

# make check は軽量（ex1のみ）→ これは Automake ハーネスでOK
TESTS = test_ex1.sh
TESTS_ENVIRONMENT = TOP_SRCDIR="$(abs_top_srcdir)" TOP_BUILDDIR="$(abs_top_builddir)"
EXTRA_DIST = test_ex1.sh test_common.sh \
             test_common_strict.sh check_eigenvalues.awk \
             audit_physics_regression.py audit_runtime_regression.py native_checkpoint.py \
             audit_wavefunction_io.f90 audit_basis_driver.f90 \
             audit_basis_symmetry.py audit_basis_symmetry_driver.f90 \
             audit_pointgroup_spectra.py \
             lex_basis/validate_v4.py lex_basis/basis_driver.f90 \
             lex_basis/lex_driver.f90 lex_basis/provenance_driver.f90 \
             lex_basis/reinitialize_driver.f90 lex_basis/checkpoint_driver.f90 \
             lex_basis/README.md \
             lex_setup_v5/validate_setup_v5.py lex_setup_v5/setup_sequence_driver.f90 \
             lex_setup_v5/expected_coverage.json lex_setup_v5/README.md \
             audit_multivector_local_mag.f90 \
             integer_kinds/checkpoint_driver.f90 integer_kinds/checkpoint_roundtrip.py \
             integer_kinds/rank_driver.f90 integer_kinds/validate_rank64.py \
             integer_kinds/cache_capacity_driver.f90 integer_kinds/validate_cache_bounds.py \
             large_capacity/preflight.py \
             large_capacity/csr_compare_driver.f90 large_capacity/run_csr_compare.py \
             large_capacity/submit_csr_compare.sh large_capacity/csr_compare.pbs \
             large_capacity/pbs_csr_compare.py large_capacity/README-csr-compare.md \
             verify_ex9.py check_release_metadata.py \
             release_archive_preflight.py test_release_guards.py \
             audit_input_validation.py audit_lanczos_shift_regression.py \
             run_ex9_reproducibility.sh test_ex9_legacy_projection.py \
             test_ex2.sh test_ex3.sh test_ex4.sh test_ex5.sh \
             test_ex6.sh test_ex7.sh test_ex8.sh test_ex9.sh \
             cpc_csr_matvec_driver.f90 cpc_csr_main_regression.py \
             cpc_blas_lapack_contract_driver.f90 \
             cpc_csr_release_regression.py \
             cpc_partial_cache_allocation_regression.py \
             cpc_coeff_cache_bound_regression.py \
             cpc_csr_direct_build_regression.py \
             cpc_csr_direct_legacy_crossbuild.py \
             cpc_cache_hotpath_regression.py \
             capacity_basis_boundary_driver.f90 \
             capacity_basis_regression.py \
             lex_limits_regression.py lex_resource_memory.py lex_resource_memory_driver.f90 \
             capacity_csr_optimizations.py \
             integer_kinds/capacity_checkpoint_driver.f90 \
             integer_kinds/capacity_checkpoint.py \
             integer_kinds/capacity_solver_driver.f90 \
             integer_kinds/capacity_solver.py \
             large_capacity/capacity.pbs \
             large_capacity/capacity_boundaries.f90 \
             large_capacity/capacity_csr_driver.f90 \
             large_capacity/capacity_pbs.py \
             large_capacity/capacity_physics.py \
             large_capacity/capacity_plan.py \
             large_capacity/capacity_run.py \
             large_capacity/capacity_status.sh \
             large_capacity/capacity_submit.sh \
             large_capacity/capacity_test.py \
             large_capacity/lex_capacity.py large_capacity/lex_capacity_driver.f90 \
             large_capacity/lex_capacity_pbs.py large_capacity/lex_capacity.pbs \
             large_capacity/lex_capacity_submit.sh large_capacity/lex_capacity_status.sh \
             large_capacity/lex_capacity_test.py \
             large_capacity/lex_scale.py large_capacity/lex_scale_driver.f90 \
             large_capacity/lex_scale_test.py \
             large_capacity/lex_scale_data/SOURCE_MANIFEST.json \
             large_capacity/lex_scale_data/planned-capacity.json \
             large_capacity/lex_scale_data/presto-31700-reference.json \
             scientific_applications/README.md \
             scientific_applications/capture_build.py \
             scientific_applications/fixtures/plateau4/input.dat \
             scientific_applications/fixtures/plateau4/list_NODmax.dat \
             scientific_applications/fixtures/plateau4/list_hvec.dat \
             scientific_applications/fixtures/plateau4/list_ij_cf.dat \
             scientific_applications/fixtures/plateau4/list_p1.dat \
             scientific_applications/fixtures/plateau4/list_p2.dat \
             scientific_applications/fixtures/plateau4/list_spin.dat \
             scientific_applications/fixtures/plateau4/list_xyz_dm_gamma.dat \
             scientific_applications/fixtures/response4/input.dat \
             scientific_applications/fixtures/response4/list_NODmax.dat \
             scientific_applications/fixtures/response4/list_hvec.dat \
             scientific_applications/fixtures/response4/list_ij_cf.dat \
             scientific_applications/fixtures/response4/list_spin.dat \
             scientific_applications/fixtures/response4/list_xyz_dm_gamma.dat \
             scientific_applications/run_native.py \
             docs_qa/README.md \
             docs_qa/candidate_inventory.py \
             docs_qa/README.md \
             docs_qa/candidate_inventory.py \
             docs_qa/check_browser.py \
             docs_qa/check_site.py \
             docs_qa/site_contract.py \
             docs_qa/candidate_ci_receipt.py \
             docs_qa/test_candidate_ci_receipt.py \
             docs_qa/test_site_links.py \
             test_evidence_pipeline.py

# check-long は“任意”なので自前ループで堅牢に実行
LONG_TESTS = \
  test_ex1.sh \
  test_ex2.sh \
  test_ex3.sh \
  test_ex4.sh \
  test_ex5.sh \
  test_ex6.sh \
  test_ex7.sh \
  test_ex8.sh \
  test_ex9.sh

.PHONY: check-long
check-long:
	@set -e; \
	echo "== Running long tests: $(LONG_TESTS) =="; \
	for t in $(LONG_TESTS); do \
	  echo "---- $$t ----"; \
	  rm -f "$$t.long.log"; \
	  TOPDIR="$(top_srcdir)" \
	  ED2_EXE="$(top_builddir)/source/QS3ED2" \
	  LONGTEST=1 $(SHELL) "$(srcdir)/$$t" > "$$t.long.log" 2>&1 || { \
	    echo "FAIL: $$t"; \
	    echo "===== last 200 lines of $$t.long.log ====="; \
	    tail -n 200 "$$t.long.log" || true; \
	    exit 1; \
	  }; \
	  echo "PASS: $$t"; \
	done; \
	echo "OK: check-long finished."
