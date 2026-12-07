####        README for Iterative DMS Identification Workflow        ####
Author: James Bazely 

Date: 07.12.26

##  ##  ##  ##
Description:

The aim of this workflow is to identify DMS which will remain robust across 
genetic groups by using a Leave One Group Out (LOGO) approach. 
DMS which are present in all iterations of differential methylation analysis
will be filtered for.

When DMA is being run across an environmental phenotype, e.g. infection status, 
this theoretically identifies those sites which are environmentally responsive
and decoupled from the underlying genetics of the individual, which is known to
be a significant contributor to methylation state. 

Importantly, we also structure our data so that a set of validation samples
are withheld throughout both LOGO feature selection and model training. 

##  ##  ##  ##
Code Structure:
    
    x SubmitPipeline.sh
        This script is only run once and acts as a master submission script 
        for the pipeline. It is responsible for generating the required environment
        for downstream analysis to work.
        
        It also submits the shell script responsible for partitioning samples 
        into training and validation sets, allowing for easier reproducibility.

        Finally, the core job submission script of the workflow is submitted 
        per-iteration by this script. 
        
        
    x masterSubmissionScript.sh
        This script is submitted once per iteration