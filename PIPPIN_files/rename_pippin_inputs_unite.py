#!/usr/bin/env python
#
# Script created by M. Vincenzi and modified for Unite.

# Unite utility to copy these Unite_rerun* files to another
# set of files with different names, and in a separate subdir.
# Include statements with file names are also modified.
# This script should be run outside of $SNDATA_ROOT.
# 
# ============================================

import os, sys, argparse, time, glob

PIPPIN_INPUT_TOPDIR = os.path.expandvars("$Unite/")

PREFIX_UNITE        = "Unite"
NAME_TO_REPLACE    = "rerun"
PREFIX_FULL_ORIG   = PREFIX_UNITE + '_' + NAME_TO_REPLACE


PIPPIN_COMMAND_LIST_FILE = "PIPPIN_COMMANDS.LIST"

# ============================
def get_args():
    parser = argparse.ArgumentParser()


    msg = "short name (<= 6 chars) to replace 'rerun' in pippin files names"
    parser.add_argument("--name_replace",  default="dum", help=msg, type=str)

    msg = "clobber existing new input dir if it already exists (default=noClobber)"
    parser.add_argument("--clobber",  help=msg, action="store_true")

    msg = "optional list of user names to assign to each pippin task"
    parser.add_argument("-u", "--users",  nargs="+", help=msg, type=str)

    # parse it
    args = parser.parse_args()

    args.PREFIX_FULL_REPLACE = PREFIX_UNITE + '_' + args.name_replace

    return args
    # end get_args

def open_inpdir_new(args):

    name_replace = args.name_replace
    clobber      = args.clobber

    inpdir_new =  'inputs_pippin_UNITE_'  + name_replace

    if os.path.exists(inpdir_new):
        if clobber :
            print(f" Clobber existing {inpdir_new}")
            os.system(f"rm -r {inpdir_new}")
        else:
            print(f" Preserve existing {inpdir_new} (use --clobber arg to remove it)")
            sys.exit("bye bye")

    print(f" Create new UNITE pippin input dir: {inpdir_new} ") 
    os.mkdir(inpdir_new)

    args.inpdir_new = inpdir_new
    return args

    
def create_new_inputs(args):

    inpdir_new   = args.inpdir_new
    name_replace = args.name_replace

    inp_orig_list = glob.glob1(PIPPIN_INPUT_TOPDIR, f"{PREFIX_FULL_ORIG}*.yml")
    inp_copy_list = []

    print(f"\n Copy original input files to {inpdir_new}")
    for inp_orig in inp_orig_list:
        inp_copy = inpdir_new + '/' + inp_orig.replace(PREFIX_FULL_ORIG, args.PREFIX_FULL_REPLACE)
        print(f"\t {inp_orig:<32} --> {inp_copy}")
        cmd_cp = f"cp {PIPPIN_INPUT_TOPDIR}/{inp_orig} {inp_copy}"
        os.system(cmd_cp)
        inp_copy_list.append(inp_copy)

    return inp_copy_list

def update_contents(args, inp_file):


    name_replace = args.name_replace
    print(f" Update include and replace RERUN->{name_replace} in {inp_copy}")

    with open(inp_file, 'r') as f:
        line_list = f.readlines()
        
    str_RERUN   = '_RERUN_'
    str_REPLACE = '_' + name_replace.upper() + '_'

    line_out_list = []
    for line in line_list:
        line  = line.rstrip()  # remove trailing space and linefeed  
        line_out = line
        if PREFIX_FULL_ORIG in line:
            line_out = line.replace(PREFIX_FULL_ORIG, args.PREFIX_FULL_REPLACE)
        if str_RERUN in line_out :
            line_out = line_out.replace(str_RERUN,str_REPLACE)
            
        line_out_list.append(line_out)

    # re-write inp file with substitution
    with open(inp_file, 'wt' ) as f:
        for line in line_out_list:
            f.write(f"{line}\n")
    return

def prepare_pippin_list(args, inp_copy_list):

    outfile = f"{args.inpdir_new}/{PIPPIN_COMMAND_LIST_FILE}"

    substring_skip_list = [ 'anchor', 'include', 'analysis' ]
    
    if args.users:
        user_list = 10 * args.users 
    else:
        user_list = [ '<replace_username>' ] * 10

    n_job = 0
    with  open(outfile, "wt") as p:
        p.write(f"# ================================================= \n")
        p.write(f"#     ***** Run these tasks in PARALLEL *****\n")
        for inp in sorted(inp_copy_list):
            inp_base = os.path.basename(inp)
            keep = True
            for substr in substring_skip_list:
                if substr in inp_base: keep = False
            if 'analysis' in inp_base:
                inp_analysis = inp_base
            if keep:
                user = user_list[n_job]
                write_pippin_command(p, inp_base, user)
                n_job += 1

        p.write(f"\n# ======================================================================== \n")
        p.write("#      ***** Run analysis AFTER all of the above have completed ***** \n");
        user = user_list[n_job]
        write_pippin_command(p, inp_analysis, user )        
        p.write('\n')
    return

def write_pippin_command(p, inp, user):
    # write pippin command for input file {inp} to file pointer p
    prefix = inp.split('.')[0]
    log_file = f"out_{prefix}.log"
    p.write(f"\n#   pippin command for user = {user} : \n")
    p.write(f"      pippin.sh  {inp} >& {log_file} & \n") 
    return

# ===================================================
if __name__ == "__main__":

    args   = get_args() 

    args = open_inpdir_new(args)

    inp_copy_list = create_new_inputs(args)
    
    print('')

    for inp_copy in inp_copy_list:        
        update_contents(args, inp_copy)
        
    prepare_pippin_list(args, inp_copy_list)

    print(f"\n Done.")
    # === END:



