
# GetReliableLipids

<img src="vignettes/figures/GRL_logo.png" height="110" />

The **GetReliableLipids** (GRL) package covers an often unseen step of the lipidomics data-analysis workflow: the curation of the annotation performed in MS-DIAL.
MS-DIAL is one of the most (or probably the most) used open source tool for the elaboration of untargeted lipidomics data, and it can assign an annotation to the extracted features.
To further increase the quality of the dataset, a manual curation of the dataset should be conducted by a lipidomics expert to exclude those annotation that are clearly implausible. This step is performed by this package through a series of functions that evaluate each annotated lipid and judge if they are reliable.


## ⚙️ Installation

Before installing, ensure the following are installed:

 - R (version ≥ 4.3.1)
 - Java (JDK), with the same architecture as R (64-bit or 32-bit).
 - Git


Then open R (or RStudio) and run the following in the R console:

```{r, eval=FALSE}
if (!require("devtools", quietly = TRUE)) {install.packages("devtools")}

devtools::install_github("FrigerioGianfranco/GetReliableLipids", dependencies = TRUE)
```

Follow the on-screen instructions to install all the dependencies.


<img src="vignettes/figures/GRL_logo_short.png" height="110" />


## 📊 Workflow

The simple workflow of the package foresees going though the following functions:

<img src="vignettes/figures/GRL_workflow.png" height="600" />


For any question or concern, do not hesitate to contact me!

