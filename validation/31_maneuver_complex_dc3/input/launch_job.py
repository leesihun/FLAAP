import sys, os
from loadskernel import program_flow
if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    k = program_flow.Kernel(sys.argv[1], pre=True, main=True, post=True, test=False,
                            path_input=os.path.join(here, 'DC3_model', 'JCLs'), path_output=os.path.join(here, 'out'))
    k.run()
