#!/usr/bin/env python3
"""Prove two-pass and one-generation spooled CSR match the native padded H.

Physical alternating mixed S=1/2,1 XYZ/DM/XXZ/full-tensor Hamiltonians,
N=4/6/8/10, one- and multi-threaded, two nonreal complex H*x vectors.
The single Fortran row generator is used with a full padded layout or
configurable staging buffers. No PRESTO access or scientific Python required.
"""
import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import subprocess

from cpc_csr_main_regression import deck
from cpc_coeff_cache_bound_regression import model_inputs, parse_values

MODES={
    "padded":("0","0","0"),
    "release":("1","1","0"),
    "direct":("1","1","1"),
    "spool":("1","1","1"),
}
MARKER="Hamiltonian action: csr-direct-build passes="


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(driver,work,n,model,threads,mode,bounded,timeout,batch=None,method=None):
    deck(work,n,0.12 if model=="complex_dm" else 0.)
    model_inputs(work,n,model)
    csr,release,direct=MODES[mode]
    env=dict(os.environ)
    for key in list(env):
        if key.startswith("ED2_CUBIC_") or key in (
                "ED2_CSR_COMPLEX_CACHE","ED2_CSR_RELEASE_PADDED_CACHE",
                "ED2_CSR_DIRECT_BUILD","ED2_CACHE_COEFF_BOUND","ED2_CSR_DIRECT_BATCH_ROWS",
                "ED2_CSR_DIRECT_METHOD",
                "ED2_REAL_CACHED_MATVEC"):
            env.pop(key,None)
    env.update(ED2_CSR_COMPLEX_CACHE=csr,
               ED2_CSR_RELEASE_PADDED_CACHE=release,
               ED2_CSR_DIRECT_BUILD=direct,
               ED2_CACHE_COEFF_BOUND=str(int(bounded)),
               OMP_NUM_THREADS=str(threads),OMP_DYNAMIC="FALSE",
               OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    if batch is not None:
        env["ED2_CSR_DIRECT_BATCH_ROWS"]=str(batch)
    if mode=="spool":
        env["ED2_CSR_DIRECT_METHOD"]="spool"
    elif method is not None:
        env["ED2_CSR_DIRECT_METHOD"]=method
    with (work/"input.dat").open("rb") as f:
        p=subprocess.run([str(driver)],cwd=work,stdin=f,
                         env=env,stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT,timeout=timeout)
    log=p.stdout.decode(errors="replace")
    (work/"stdout.log").write_text(log)
    assert p.returncode==0,(work,p.returncode,log[-2500:])
    assert (MARKER in log)==(mode in ("direct","spool"))
    assert ("CPC_CSR_PADDED_RELEASE_PASS" in log)==(mode!="padded")
    assert ("CPC_CSR_PADDED_RETAINED_PASS" in log)==(mode=="padded")
    assert log.count("CPC_CSR_DENSE_REFERENCE_PASS")==(
        2 if n<=6 else 0)
    dimension=6**(n//2)
    assert "CPC_CSR_H_VECTOR_DIM={}".format(dimension) in log
    proof=work/"csr_matvec_bits.txt"
    assert len(proof.read_bytes().splitlines())==2*dimension
    if mode in ("direct","spool"):
        stage=re.search(
            r"csr-direct-build passes=(\d+), max_staging_bytes=(\d+), peak_cache_payload_upper_bytes=(\d+)",
            log)
        csr_m=re.search(
            r"csr-complex cache entries=(\d+), extra_bytes=(\d+)",log)
        assert stage and csr_m,(work,"missing native CSR memory provenance")
        passes,stage_bytes,peak=map(int,stage.groups())
        entries,csr_bytes=map(int,csr_m.groups())
        expected_passes=1 if mode=="spool" else 2
        expected_method="spool" if mode=="spool" else "two_pass"
        assert passes==expected_passes and entries>=dimension
        assert "ED2_CSR_DIRECT_METHOD "+expected_method in log
        rowptr_bytes=8*(dimension+1)
        assert csr_bytes==rowptr_bytes+20*entries
        generated=re.search(r"ED2_CSR_DIRECT_ROWS_GENERATED (\d+)",log)
        spool_size=re.search(r"ED2_CSR_DIRECT_SPOOL_BYTES (\d+)",log)
        assert generated and spool_size,(work,"missing native construction counters")
        generated_rows=int(generated.group(1))
        spool_bytes=int(spool_size.group(1))
        assert generated_rows==expected_passes*dimension
        assert spool_bytes==(20*entries if mode=="spool" else 0)
        expected_peak=(max(rowptr_bytes+2*stage_bytes,csr_bytes)
                       if mode=="spool" else csr_bytes+stage_bytes)
        assert peak==expected_peak and stage_bytes>0
        width=int(re.search(r"Current MNTE =\s*(\d+)",log).group(1))+1
        assert stage_bytes==20*width*min(64 if batch is None else batch,dimension)
        assert "ED2_CSR_DIRECT_BATCH_ROWS {}".format(min(64 if batch is None else batch,dimension)) in log
        memory={"peak_cache_payload_upper_bytes":peak,
                "max_staging_bytes":stage_bytes,
                "csr_bytes":csr_bytes,
                "physical_rows_generated":generated_rows,
                "spool_bytes":spool_bytes}
    else:
        memory={}
    array_proof=work/"csr_arrays.bin"
    return {"hash":sha(proof),"proof":proof,
            "array_hash":sha(array_proof) if array_proof.exists() else None,
            "input":tuple(sha(work/name) for name in (
                "input.dat","spins.dat","caps.dat","bonds.dat","fields.dat")),
            **memory}


def compare(root,driver,n,model,t,timeout,fast_math):
    data={}
    for mode,bound in itertools.product(MODES,(False,True)):
        work=root/"s{}-{}-t{}-{}-bound{}".format(
            n,model,t,mode,int(bound))
        data[mode,bound]=run(driver,work,n,model,t,mode,bound,timeout)
    assert len({v["input"] for v in data.values()})==1
    for mode in MODES:
        assert data[mode,False]["hash"]==data[mode,True]["hash"],(
            "Coefficient width changed full H*x IEEE bits",n,model,t,mode)
    if fast_math:
        base=parse_values(data["padded",False]["proof"])
        scale=max(1.0,max(abs(z) for z in base))
        for item in data.values():
            alternative=parse_values(item["proof"])
            assert len(base)==len(alternative)
            assert max(abs(a-b) for a,b in zip(base,alternative))<=1e-12*scale
    else:
        assert len({v["hash"] for v in data.values()})==1,(
            "Strict full native complex H*x bit difference",n,model,t)
    chosen=data["direct",True]
    # Direct CSR must preserve the full ordered arrays, not just H*x.
    assert chosen["array_hash"] is not None
    assert all(data[mode,bound]["array_hash"]==chosen["array_hash"]
               for mode in ("release","direct","spool") for bound in (False,True))
    batches=(1,7,1024,4096,65536) if n<=6 else (7,1024,4096)
    for mode,batch in itertools.product(("direct","spool"),batches):
        # Direct's unset default is covered above; all explicit batches also
        # certify that ED2_CSR_DIRECT_METHOD=two_pass preserves that default.
        alternative=run(driver,root/"s{}-{}-t{}-{}-batch{}".format(n,model,t,mode,batch),
                        n,model,t,mode,True,timeout,batch=batch,method="two_pass")
        assert alternative["input"]==chosen["input"]
        assert alternative["array_hash"]==chosen["array_hash"],(
            "ordered CSR changed",n,model,t,mode,batch)
        assert alternative["hash"]==chosen["hash"],(
            "direct H*x changed",n,model,t,mode,batch)
    print("CSR_DIRECT_PHYSICS_PASS sites={} model={} threads={}"
          .format(n,model,t),flush=True)
    return {"sites":n,"model":model,"threads":t,
            "direct_peak_cache_payload_upper":chosen["peak_cache_payload_upper_bytes"],
            "csr_bytes":chosen["csr_bytes"],
            "maximum_staging_bytes":chosen["max_staging_bytes"],
            "spool_peak_cache_payload_upper":data["spool",True]["peak_cache_payload_upper_bytes"],
            "spool_bytes":data["spool",True]["spool_bytes"],
            "spool_rows_generated":data["spool",True]["physical_rows_generated"],
            "two_pass_batch_checks":len(batches),
            "spool_batch_checks":len(batches),
            "batch_checks":2*len(batches)}


def reject(root,driver,name,overrides,expected,partial=False):
    work=root/("reject-"+name)
    deck(work,4,0.12,partial=partial)
    env=dict(os.environ)
    env.update(ED2_CSR_COMPLEX_CACHE="1",
               ED2_CSR_RELEASE_PADDED_CACHE="1",
               ED2_CSR_DIRECT_BUILD="1",
               ED2_CACHE_COEFF_BOUND="1",
               OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
    env.pop("ED2_CSR_DIRECT_BATCH_ROWS",None)
    env.pop("ED2_CSR_DIRECT_METHOD",None)
    env.update(overrides)
    with (work/"input.dat").open("rb") as f:
        p=subprocess.run([str(driver)],cwd=work,stdin=f,
                         env=env,stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT,timeout=60)
    output=p.stdout.decode(errors="replace")
    assert p.returncode!=0 and expected in output,(
        name,p.returncode,output[-1500:])
    print("CSR_DIRECT_INVALID_INPUT_REJECTED "+name,flush=True)


def reject_spool_write_limit(root,driver):
    """Exercise an actual spool I/O error without filling the filesystem.

    Limit only the driver child, block SIGXFSZ so its Fortran IOSTAT path
    handles EFBIG, and inspect a dedicated temporary-file directory.
    """
    if os.name!="posix":
        return {"status":"SKIP","reason":"POSIX file-size limits unavailable"}
    import signal
    try:
        import resource
    except ImportError:
        return {"status":"SKIP","reason":"resource module unavailable"}
    if (not hasattr(signal,"SIGXFSZ") or not hasattr(signal,"pthread_sigmask")
            or not hasattr(resource,"RLIMIT_FSIZE")):
        return {"status":"SKIP","reason":"RLIMIT_FSIZE or POSIX signal masks unavailable"}
    work=root/"reject-spool-write-limit"
    deck(work,4,0.12)
    tmp=work/"scratch"
    tmp.mkdir()
    env=dict(os.environ)
    for key in list(env):
        if key.startswith("ED2_CUBIC_") or key.startswith("ED2_CSR_"):
            env.pop(key,None)
    env.update(ED2_CSR_COMPLEX_CACHE="1",ED2_CSR_RELEASE_PADDED_CACHE="1",
               ED2_CSR_DIRECT_BUILD="1",ED2_CSR_DIRECT_METHOD="spool",
               ED2_CSR_DIRECT_BATCH_ROWS="64",ED2_CACHE_COEFF_BOUND="1",
               OMP_NUM_THREADS="1",OMP_DYNAMIC="FALSE",OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1",TMPDIR=str(tmp.resolve()),
               FORT_TMPDIR=str(tmp.resolve()))

    def limit_child_files():
        # Fortran runtimes may install their own handlers during startup.
        # The inherited blocked mask keeps the I/O failure synchronous.
        signal.pthread_sigmask(signal.SIG_BLOCK,{signal.SIGXFSZ})
        resource.setrlimit(resource.RLIMIT_FSIZE,(256,256))

    with (work/"input.dat").open("rb") as f:
        process=subprocess.run([str(driver)],cwd=work,stdin=f,env=env,
                               stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                               preexec_fn=limit_child_files,timeout=60)
    output=process.stdout.decode(errors="replace")
    (work/"stdout.log").write_text(output)
    # Runtimes may report a buffered short write only during readback.
    io_error=re.search(
        r"ED2_CSR_DIRECT_METHOD spool (?:(?:write|flush) failed|read scratch batch):",output)
    assert process.returncode!=0 and io_error,(
        "spool write failure was not handled",process.returncode,output[-2500:])
    assert "Hamiltonian action: csr-complex cache entries=" not in output
    assert not (work/"csr_arrays.bin").exists(),"failed spool published CSR proof"
    assert not list(tmp.iterdir()),("scratch file left after spool write failure",str(tmp))
    print("CSR_DIRECT_INVALID_INPUT_REJECTED spool-write-limit",flush=True)
    return {"status":"PASS","file_size_limit_bytes":256,
            "scratch_files_remaining":0}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--driver",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--sizes",default="4,6,8")
    p.add_argument("--threads",default="1,4")
    p.add_argument("--models",
                   default="real_xyz,complex_dm,u1_xxz,full_tensor")
    p.add_argument("--timeout",type=int,default=180)
    p.add_argument("--allow-fp-reassociation",action="store_true")
    args=p.parse_args()
    root=args.output.resolve()
    root.mkdir(parents=True,exist_ok=False)
    driver=args.driver.resolve(strict=True)
    sizes=[int(n) for n in args.sizes.split(",")]
    threads=[int(t) for t in args.threads.split(",")]
    models=args.models.split(",")
    assert sizes and all(n in (4,6,8,10) for n in sizes)
    assert threads and all(t>0 for t in threads)
    valid=("real_xyz","complex_dm","u1_xxz","full_tensor")
    assert models and all(m in valid for m in models)
    rows=[compare(root,driver,n,model,t,args.timeout,
                  args.allow_fp_reassociation)
          for n,model,t in itertools.product(sizes,models,threads)]
    reject(root,driver,"missing-csr",
           {"ED2_CSR_COMPLEX_CACHE":"0"},
           "ED2_CSR_DIRECT_BUILD requires ED2_CSR_COMPLEX_CACHE=1")
    reject(root,driver,"missing-release",
           {"ED2_CSR_RELEASE_PADDED_CACHE":"0"},
           "ED2_CSR_DIRECT_BUILD requires ED2_CSR_RELEASE_PADDED_CACHE=1")
    reject(root,driver,"invalid-flag",
           {"ED2_CSR_DIRECT_BUILD":"2"},
           "ED2_CSR_DIRECT_BUILD must be 0 or 1")
    reject(root,driver,"oversized-flag",
           {"ED2_CSR_DIRECT_BUILD":"11111111111111111111"},
           "ED2_CSR_DIRECT_BUILD flag too long or invalid")
    reject(root,driver,"partial-cache",{},
           "ED2_CSR_DIRECT_BUILD requires fully cached matrix",
           partial=True)
    invalid_batches=("", "0", "-1", "1.5", "1,2", "65537", "999999999999", "1"*33)
    for i,value in enumerate(invalid_batches):
        reject(root,driver,"batch-{}".format(i),
               {"ED2_CSR_DIRECT_BATCH_ROWS":value},"ED2_CSR_DIRECT_BATCH_ROWS")
    invalid_methods=("", "invalid", "spool"*20)
    for i,value in enumerate(invalid_methods):
        reject(root,driver,"method-{}".format(i),
               {"ED2_CSR_DIRECT_METHOD":value},"ED2_CSR_DIRECT_METHOD")
    # The method option must not enable direct construction on its own or
    # reject otherwise valid padded-mode inputs when that option is unused.
    n,model,t=sizes[0],models[0],threads[0]
    padded_proof=root/"s{}-{}-t{}-padded-bound0".format(n,model,t)/"csr_matvec_bits.txt"
    for i,value in enumerate(("spool","invalid")):
        inactive=run(driver,root/"inactive-method-{}".format(i),
                     n,model,t,"padded",False,args.timeout,method=value)
        assert inactive["hash"]==sha(padded_proof)
        assert inactive["array_hash"] is None
    io_failure=reject_spool_write_limit(root,driver)
    invalid_count=5+len(invalid_batches)+len(invalid_methods)+(io_failure["status"]=="PASS")
    (root/"summary.json").write_text(json.dumps({
        "status":"PASS","cases":len(rows),"results":rows,
        "fast_math":args.allow_fp_reassociation,"invalid":invalid_count,
        "batch_checks":sum(row["batch_checks"] for row in rows),
        "two_pass_batch_checks":sum(row["two_pass_batch_checks"] for row in rows),
        "spool_batch_checks":sum(row["spool_batch_checks"] for row in rows),
        "spool_io_failure":io_failure,
        "inactive_method_checks":2,
        "memory_note":"cache-array payload upper bound, NOT physical peak RSS"
    },indent=2)+"\n")
    print("CSR_DIRECT_REGRESSION_PASS cases={} invalid={}".format(len(rows),invalid_count),
          flush=True)


if __name__=="__main__":
    main()
