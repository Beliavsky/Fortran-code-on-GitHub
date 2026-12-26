## Neural Networks and Machine Learning

* [Neural Network Libraries](#neural-network-libraries) (12)
* [Calling PyTorch, TensorFlow, and Other ML Frameworks](#calling-pytorch-tensorflow-and-other-ml-frameworks) (18)
* [Large Language Models and Transformers](#large-language-models-and-transformers) (7)
* [Classical Machine Learning and Gaussian Processes](#classical-machine-learning-and-gaussian-processes) (14)

### Neural Network Libraries

[Adaptive Training for High Efficiency Neural Network Applications (ATHENA)](https://github.com/nedtaylor/athena): library for developing and handling neural networks (with a focus on convolutional neural networks), by Ned Taylor

[fnn](https://github.com/cerea-daml/fnn): implements simple, sequential neural networks, by CEREA DA-ML team. Once a network is constructed, the forward operator is available with apply_forward and can be applied both in training and inference mode. 

[fortnet](https://github.com/vanderhe/fortnet): using atom-centered symmetry functions to characterize local atomic environments, Fortnet provides easy access to the Behler-Parrinello-Neural-Network architecture to predict atomic or global properties of a physical system, featuring powerful but optional MPI parallelism, by vanderhe

[fortran-NeuralNetwork](https://github.com/Jonas-Finkler/fortran-NeuralNetwork): Simple implementation of a neural network, implemented in Fortran, by Jonas-Finkler 

[Inference-Engine](https://github.com/BerkeleyLab/inference-engine): software library by Damian Rouson et al. for researching ways to efficiently propagate inputs through deep, feed-forward neural networks exported from Python by the companion package nexport

[nerofort](https://github.com/rae-ra/nerofort): implements a convolutional neural network (CNN), by Rares Polenciuc, inspired by the instructions provided in [Python and Machine Learning](https://pythonandml.github.io/dlbook/content/intro.html)

[Neural Network](https://github.com/anjohan/neuralnetwork): simple, fully connected, dense, deep neural network, implemented in modern Fortran and parallelised using coarrays, by anjohan

[neural-fortran](https://github.com/modern-fortran/neural-fortran): parallel neural net microframework, from modern-fortran

[Neural-nets-in-FORTRAN](https://github.com/WildSmilodon/Neural-nets-in-FORTRAN): neural network implementation by Jure Ravnik. The size, number of hidden layers and activation function type can be selected, and training is done via gradient descent or via genetic optimization.

[NN_MOD](https://github.com/thchang/NN_MOD): Fortran 2008 Module/Class for training neural network regressors, by thchang

[roseNNa](https://github.com/comp-physics/roseNNa): fast, portable, and minimally-intrusive library for neural network inference, by Ajay Bati and Spencer Bryngelson. The library is optimized Fortran and outperforms PyTorch (by a factor between 2 and 5x) for the relatively small neural networks used in physics applications, like CFD.

[Tangent-linear and adjoint test of a neural network (nn_tl_ad)](https://github.com/samhatfield/nn_tl_ad): fully-connected neural network implemented in Fortran, along with its "tangent-linear" and "adjoint" versions (i.e. the Jacobian and transpose of the Jacobian), by Sam Hatfield. It also includes standard tests for the consistency of these.


### Calling PyTorch, TensorFlow, and Other ML Frameworks

[Easy Neural Networks for Use in Fortran (ENNUF)](https://github.com/metoffice/ennuf): software for translating machine learning models defined in Python into Fortran code, from the UK Met Office.

[FKB](https://github.com/scientific-computing/FKB): two-way deep learning bridge between Keras and Fortran, from scientific-computing

[forncnn](https://github.com/mizu-bai/forncnn): experimental Fortran binding for [ncnn](https://github.com/Tencent/ncnn) c_api, by mizu-bai. Ncnn is a high-performance neural network inference framework optimized for the mobile platform.

[Fortran-ML-Interface](https://github.com/RWTH-HPC/Fortran-ML-Interface): interface to the [AIxeleratorService](https://github.com/RWTH-HPC/AIxeleratorService), a library to couple HPC applications with machine/deep learning inference accelerated on GPUs or other devices, from RWTH-HPC

[fortran-tf-lib](https://github.com/Cambridge-ICCS/fortran-tf-lib): code and examples on directly calling Tensorflow / Pytorch / Keras ML models from Fortran, from Cambridge-ICCS

[Fortran-Torch-Adapter](https://github.com/luc99hen/FTA): integrates a deep learning model into a Fortran environment, by luc99hen

[fortran2xgb](https://github.com/christophkeller/fortran2xgb): interface for calling XGBoost from Fortran, by Christoph Keller. The idea is to train an XGBoost model externally, e.g. in Python, then save that model to disk (in the XGBoost internal binary format, e.g. using Booster.save_model() in Python), and later call the model from Fortran to make a prediction.

[fortran_calls_tensorflow](https://github.com/putschblos/fortran_calls_tensorflow): how to calls a TensorFlow from Fortran 2003, by putschblos

[fortran_dnn_from_tf](https://github.com/ajfurlong/fortran_dnn_from_tf): provides a straightforward yet very accurate framework for using deep neural networks (DNNs) previously trained with TensorFlow to make predictions in a Fortran project, by ajfurlong. This approach allows Fortran programs to leverage the predictive power of TensorFlow-trained models without requiring complex integration or dependencies beyond HDF5 for data handling. Also [fortran_bayesian_nn_from_tf](https://github.com/ajfurlong/fortran_bayesian_nn_from_tf) for Bayesian neural networks.

[FTorch](https://github.com/Cambridge-ICCS/FTorch): code and examples on directly calling Pytorch ML models from Fortran, from Cambridge-ICCS

[ML4ESM](https://github.com/tzhang-ccs/ML4ESM): code associated with paper [A Fortran–Python interface for integrating machine learning parameterization into earth system models](https://gmd.copernicus.org/articles/18/1917/2025/), by Tao Zhang et al., <i>Geoscientific Model Development</i> (2025)

[mlx-fortran](https://github.com/hael/mlx-fortran): interface to [MLX](https://github.com/ml-explore/mlx), Apple's array framework for the unified CPU/GPU memory of Apple silicon, built on MLX's C API [mlx-c](https://github.com/ml-explore/mlx-c), by Hans Elmlund

[pytorch-fortran](https://github.com/alexeedm/pytorch-fortran): provides Fortran HPC codes with a simple way to use Pytorch deep learning framework, so that Fortran developers can take advantage of rich and optimized Torch ecosystem from within their existing codes.

[pytorch_from_fortran](https://github.com/ChrisDeGrendele/pytorch_from_fortran): PyTorch neural network called from Fortran, by Chris DeGrendele. A C helper library (built with Python/NumPy C APIs), allows the Fortran code (via iso_c_binding) to directly execute the PyTorch model and exchange numerical data.

[TensorFlow Fortran Binding library (TFFB)](https://github.com/flexi-framework/tffb): loads and evaluates Keras models directly from Fortran in a straightforward manner. Associated preprint: [Towards Exascale CFD Simulations Using the Discontinuous Galerkin Solver FLEXI](https://arxiv.org/abs/2306.12891), by Marcel Blind, Min Gao, Daniel Kempf, Patrick Kopper, Marius Kurz, Anna Schwarz, and Andrea Beck, 2023.

[TensorFlow to Fortran (tf2)](https://github.com/ivanZanardi/tf2): enables the integration of TensorFlow models into C++/Fortran projects seamlessly, without the need for TensorFlow installation or compilation, by Ivan Zanardi

[TorchFort](https://github.com/NVIDIA/TorchFort): deep learning training and inference interface from NVIDIA for HPC programs implemented using LibTorch, the C++ backend used by the PyTorch framework. This library can be invoked directly from Fortran or C/C++ programs.

[wandb-fortran](https://github.com/nedtaylor/wandb-fortran): interface for [Weights & Biases](https://wandb.ai/site/) to enable training metrics logging and sweeps directly in Fortran, by Ned Taylor


### Large Language Models and Transformers

[fastGPT](https://github.com/certik/fastGPT): fast GPT-2 inference, by Ondřej Čertík, described in a post [FastGPT: Faster than PyTorch in 300 Lines of Fortran](https://ondrejcertik.com/blog/2023/03/fastgpt-faster-than-pytorch-in-300-lines-of-fortran/)

[ferrite](https://github.com/rbitr/ferrite): code for simple, lightweight transformers, such as a [Sentence Transformer](https://www.sbert.net/index.html), by Andrew Marble

[FortInfer](https://github.com/thirawat27/FortInfer): modern LLM inference engine written from scratch, by Thirawat Sinlapasomsak. It runs the same GGUF files as llama.cpp and decodes on an NVIDIA GPU at 76–96 % of llama.cpp's speed (91 % on average).

[fortransformer](https://github.com/pueo-labs/fortransformer): transformer inference engine, by Nick Seal. Verified against llama.cpp, run on every CPU and GPU its compilers can target, and kept small enough to read end to end.

[llama2.f90](https://github.com/rbitr/llama2.f90): Toy LLaMA2 model inference, by rbitr, based on [llama2.c](https://github.com/karpathy/llama2.c) by Andrej Karpathy

[qwen3.8-27B](https://github.com/certik/qwen3.8-27B): Qwen3.8-27B (MLX 8-bit) inference: C reference, Fortran (LFortran GPU) and CUDA, by Ondřej Čertík

[rwkv.f90](https://github.com/FortAI-Hub/rwkv.f90): port by Matteo Grella and Marco Nicola of RWKV-LM, an open-source large language model initially developed in Python. RWKV is an RNN with Transformer-level LLM performance, which can also be directly trained like a GPT transformer


### Classical Machine Learning and Gaussian Processes

[ANN-Fortran](https://github.com/Box-Tools/ANN-Fortran): Fortran-C interface from Box-Tools for using [ANN](http://www.cs.umd.edu/~mount/ANN/), a C++ library for both exact and approximate nearest neighbor searching in spaces of various dimensions, by David M. Mount and Sunil Arya

[autofit](https://github.com/Auto-Mech/autofit): fit permutationally invariant polynomials (PIPs), by Auto-Mech

[fortgp](https://github.com/lazy-fortran/fortgp): implementation of exact, zero-mean scalar Gaussian-process regression, by Christopher Albert. The squared-exponential covariance has amplitude measured as a standard deviation and one positive length per input dimension, in that input's units.

[FortLearner](https://github.com/NaoMatch/FortLearner): linear regression, logistic regression, stochastic gradient descent, decision trees, ensemble trees, boosting trees, and dimension reduction, by NaoMatch

[fortml](https://github.com/lazy-fortran/fortml): machine-learning library providing dense regression (including weighted Bayesian-ridge posterior inference), binary classification, neural models, exact and approximate Gaussian processes, lazy linear operators, and optimizer-facing derivative products, by Christopher Albert

[Fortran FLANN binding](https://github.com/ivan-pi/fortran-flann): Fortran bindings to the FLANN library for performing fast approximate nearest neighbor searches in high dimensional spaces, by ivan-pi

[gpf](https://github.com/ots22/gpf): small Fortran library for Gaussian process regression. It currently implements value predictions with dense Gaussian processes, and projected-process approximate Gaussian processes

[KohonenF03](https://github.com/khaors/KohonenF03): library for Self-Organizing Maps, by Oscar Garcia-Cabrejo. Self-Organizing Maps or Kohonen Maps are powerful computational tools to cluster multivariate data using a topology preservation approach

[KohonenF08](https://github.com/khaors/KohonenF08): library for Self-Organizing Maps using object-oriented programming and modern Fortran features, by Oscar Garcia-Cabrejo

[MlFortran](https://github.com/Etdescamps/MlFortran): library designed for the writing and the development of Complex System models, by Etienne Descamps. It is written in a modern object-oriented Fortran 2008 and has a C and C++ interface. Its aim is to ease the development of complex models in lower level language such as C/C++ and Fortran by providing structures and algorithms that can be found in higher level programming language such as Matlab or Python/SciPy.

[mlxanes](https://github.com/tneth/mlxanes): machine learning x-ray absorption near edge structure: An OpenMP parallelised multivariate linear regression Fortran program for predicting XANES spectra from an xyz file, by tneth

[NetsPredict](https://github.com/vidaurre/NetsPredict): Matlab code by Diego Vidaurre and Steve Smith calling Fortran code for elastic net with squared-error loss. It makes cross-validation predictions with elastic net, taking into account the structure of the data to organise the cross-validation folds (necessary e.g. when the data points are subjects and the subjects are family-related).

[ParallelForest](https://github.com/bert9bert/ParallelForest): R package implementing random forest classification using parallel computing, built with Fortran and OpenMP in the backend, by bert9bert

[util](https://github.com/tchlux/util): machine learning, optimization, and data science utilities package, by tchlux. [tlux](https://github.com/tchlux/tlux) has code for nonlinear regression and the ball tree algorithm for nearest neighbors
