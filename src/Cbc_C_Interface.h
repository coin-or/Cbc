/*
  Copyright (C) 2004 International Business Machines Corporation and others.
  All Rights Reserved.

  This code is licensed under the terms of the Eclipse Public License (EPL).
*/
#ifndef CbcModelC_H
#define CbcModelC_H

/* include all defines and ugly stuff */
#include "CbcConfig.h"
#include "CoinTypes.h"

#ifdef _MSC_VER
#define CBC_LINKAGE __stdcall
#define CBC_LINKAGE_CB __cdecl
#else
#define CBC_LINKAGE
#define CBC_LINKAGE_CB
#endif

#include <stddef.h>

/**
 * @file Cbc_C_Interface.h
 * @author COIN-OR CBC Development team
 * @date 15 Aug 2019
 *
 * The C API for the COIN-OR Branch-and-Cut solver
 * 
 */

/*
 * Original version contributed by Bob Entriken,
 * significantly updated by Miles Lubin.
 * 2018: several updates by Haroldo 
 */

#ifdef __cplusplus
extern "C" {
#endif

typedef struct Cbc_Model Cbc_Model;

/*! Which method should be used to solve the linear programming problem.
 *  If a problem with integer variables, this affects only the root node.
 * */
enum LPMethod {
  LPM_Auto           = 0,  /*! Picks LPM_Racing with threads >= 2, otherwise LPM_Recommend. Root settings do not replace the independent reoptimization settings. */
  LPM_Dual           = 1,  /*! Dual simplex */
  LPM_Primal         = 2,  /*! Primal simplex */
  LPM_Barrier        = 3,  /*! The barrier algorithm */
  LPM_BarrierNoCross = 4,  /*! Barrier algorithm, not to be followed by crossover */
  LPM_Racing         = 5,  /*! Opportunistic parallel LP racing: multiple LP method configurations (dual simplex, primal with Idiot crash, primal with Sprint) run in parallel threads and the first to reach optimality wins. Requires at least 2 threads (INT_PARAM_THREADS); with fewer it silently degrades to LPM_Recommend. */
  LPM_Recommend      = 6   /*! Sequential root LP policy: four feature-based primal/Idiot exceptions, otherwise dual simplex with perturbation 72. */
};

/*! Algorithm for ordinary LP reoptimization, independent of LPMethod.
 * Specialized strong-branching hot starts and fast fathoming are unchanged.
 */
enum ReoptMethod {
  REOPT_Auto = 0, /*! Existing algorithm hints and optimized simplex paths (default). */
  REOPT_Dual = 1, /*! Warm-start dual simplex, overriding algorithm hints. */
  REOPT_Primal = 2, /*! Warm-start primal simplex, overriding algorithm hints. */
  REOPT_Barrier = 3, /*! Barrier with crossover to a new basis; not a warm-start interior-point solve. */
  REOPT_Racing = 4 /*! Race warm dual and primal simplex; requires INT_PARAM_THREADS >= 2. */
};

/*! Whether specific presolve reductions should be disabled
 * */
enum LPReductions {
  LPR_Default = 0, /*! Solver will use default presolve transformations */
  LPR_NoDualReds = 1 /*! Dual reduction transformation will be disabled */
};

/*! Selects the pivot selection strategy to be used
 * in the dual simplex algorithm.
 * */
enum DualPivot {
  DP_Auto       = 0,  /*! Solver will decide automatically which method to use */
  DP_Dantzig    = 1,  /*! Simple strategy, implemented as example. */
  DP_Steepest   = 2,  /*! Default strategy */
  DP_Partial    = 3,  /*! Same as steepest, but examines a subset of choices. */
  DP_PESteepest = 4   /*! Positive edge criterion, tries to avoid degenerate moves. Influenced by the psi parameter */
};

/*! Type of cutting plane */
enum CutType {
  CT_Probing          =  0,  /*! Cuts generated evaluating the impact of fixing bounds for integer variables */
  CT_Gomory           =  1,  /*! Gomory cuts obtained from the tableau, implemented by John Forrest  */
  CT_GMI              =  2,  /*! Gomory cuts obtained from the tableau, implementation from Giacomo Nannicini focusing on safer cuts */
  CT_RedSplit         =  3,  /*! Reduce and split cuts, implemented by Francois Margot */
  CT_RedSplitG        =  4,  /*! Reduce and split cuts, implemented by Giacomo Nannicini */
  CT_FlowCover        =  5,  /*! Flow cover cuts */
  CT_MIR              =  6,  /*! Mixed-integer rounding cuts */
  CT_TwoMIR           =  7,  /*! Two-phase Mixed-integer rounding cuts */
  CT_LaTwoMIR         =  8,  /*! Two-phase Mixed-integer rounding cuts, requested with the Lagrangean variant selected. NOTE: through Cbc_generateCuts() this behaves exactly as CT_TwoMIR -- the Lagrangean path needs to know which rows are cuts rather than part of the formulation, and a C caller has no way to say. See the comment on the CT_LaTwoMIR case in Cbc_C_Interface.cpp. There is deliberately no CT_LaGomory, for the same reason. */
  CT_LiftAndProject   =  9,  /*! Lift and project cuts */
  CT_ResidualCapacity = 10,  /*! Residual capacity cuts */
  CT_ZeroHalf         = 11,  /*! Zero-half cuts */
  CT_Clique           = 12,  /*! Clique cuts */
  CT_OddWheel         = 13,  /*! Lifted odd-hole inequalities */
  CT_KnapsackCover    = 14,  /*! Knapsack cover cuts */
};

/*! Double parameters
 * */
enum DblParam {
  DBL_PARAM_PRIMAL_TOL              = 0,  /*! Tollerance to consider a solution feasible in the linear programming solver. */
  DBL_PARAM_DUAL_TOL                = 1,  /*! Tollerance for a solution to be considered optimal in the linear programming solver. */
  DBL_PARAM_ZERO_TOL                = 2,  /*! Coefficients less that this value will be ignored when reading instances */
  DBL_PARAM_INT_TOL                 = 3,  /*! Maximum allowed distance from integer value for a variable to be considered integral */
  DBL_PARAM_PRESOLVE_TOL            = 4,  /*! Tollerance used in the presolver, should be increased if the pre-solver is declaring infeasible a feasible problem */
  DBL_PARAM_TIME_LIMIT              = 5,  /*! Time limit in seconds */
  DBL_PARAM_PSI                     = 6,  /*! Two dimensional princing factor in the Positive Edge pivot strategy. */
  DBL_PARAM_CUTOFF                  = 7,  /*! Only search for solutions with cost less-or-equal to this value. */
  DBL_PARAM_ALLOWABLE_GAP           = 8,  /*! Allowable gap between the lower and upper bound to conclude the search */
  DBL_PARAM_GAP_RATIO               = 9,   /*! Stops the search when the difference between the upper and lower bound is less than this fraction of the larger value */
  DBL_PARAM_MAX_SECS_NOT_IMPROV_FS  = 10, /*! Maximum processing time without improving best solution, after a feasible solution is found */
};
#define N_DBL_PARAMS 11

/*! Integer parameters */
enum IntParam {
  INT_PARAM_PERT_VALUE              = 0,  /*! Method of perturbation, -5000 to 102, default 50 */
  INT_PARAM_IDIOT                   = 1,  /*! Parameter of the "idiot" method to try to produce an initial feasible basis. -1 let the solver decide if this should be applied; 0 deactivates it and >0 sets number of passes. */
  INT_PARAM_STRONG_BRANCHING        = 2,  /*! Number of variables to be evaluated in strong branching. */
  INT_PARAM_CUT_DEPTH               = 3,  /*! Sets the application of cuts to every depth multiple of this value. -1, the default value, let the solve decide. */
  INT_PARAM_MAX_NODES               = 4,  /*! Maximum number of nodes to be explored in the search tree */
  INT_PARAM_NUMBER_BEFORE           = 5,  /*! Number of branches before trusting pseudocodes computed in strong branching. */
  INT_PARAM_FPUMP_ITS               = 6,  /*! Maximum number of iterations in the feasibility pump method. */
  INT_PARAM_MAX_SOLS                = 7,  /*! Maximum number of solutions generated during the search. Stops the search when this number of solutions is found. */
  INT_PARAM_CUT_PASS_IN_TREE        = 8,  /*! Maximum number of cuts passes in the search tree (with the exception of the root node). Default 1. */
  INT_PARAM_THREADS                 = 9,  /*! Number of threads that can be used in the branch-and-bound method. Also bounds the LP-relaxation solve (Cbc_solveLinearProgram): LPM_Racing needs >= 2 to race, and LPM_Auto only selects racing when >= 2 threads are available. */
  INT_PARAM_CUT_PASS                = 10, /*! Number of cut passes in the root node. Default -1, solver decides */
  INT_PARAM_LOG_LEVEL               = 11, /*! Verbosity level, from 0 to 2 */
  INT_PARAM_MAX_SAVED_SOLS          = 12, /*! Size of the pool to save the best solutions found during the search. */
  INT_PARAM_MULTIPLE_ROOTS          = 13, /*! Multiple root passes to get additional cuts and solutions. */
  INT_PARAM_ROUND_INT_VARS          = 14, /*! If integer variables should be round to remove small infeasibilities. This can increase the overall amount of infeasibilities in problems with both continuous and integer variables */
  INT_PARAM_RANDOM_SEED             = 15, /*! When solving LP and MIP, randomization is used to break ties in some decisions. This changes the random seed so that multiple executions can produce different results */
  INT_PARAM_ELAPSED_TIME            = 16, /*! When =1 use elapsed (wallclock) time, otherwise use CPU time */
  INT_PARAM_CGRAPH                  = 17, /*! Conflict graph: controls if the conflict graph is created or not. 0: off, 1: auto, 2: on 3: fast weaker clique sep */
  INT_PARAM_CLIQUE_MERGING          = 18, /*! Clique merging options: 0: off , 1 auto , 2 before solving LP, 3 after solving LP and pre-processing */
  INT_PARAM_MAX_NODES_NOT_IMPROV_FS = 19, /*! Maximum number of nodes processed without improving best solution, after a feasible solution is found */
  INT_PARAM_LP_FAST_PREPROCESS      = 20, /*! Deprecated, no longer has any effect: Cbc_resolve()/Cbc_solveLinearProgram() only solve the LP relaxation as-is and no longer perform bound-tightening preprocessing. Kept only so existing code that sets this parameter keeps compiling/linking. Has no effect on MIP solves (Cbc_solve) either, which control preprocessing via the fastPreProcessLevel parameter. */
  INT_PARAM_MAX_ITER                = 21, /*! Maximum number of simplex iterations for LP solves (Cbc_resolve / Cbc_solveLinearProgram). Default INT_MAX (no limit). */
  INT_PARAM_MIPSTART_FIX            = 22, /*! Which columns a MIP start fixes before its LP is re-solved to fill in the values it did not supply. 0 (default): integers only, and every integer the start does not name is taken to be zero -- which is what a start listing just the nonzero integers means. 1: integers only, leaving unnamed ones free between their own bounds -- use this when the start is complete over the integers, since it avoids forcing values the LP would otherwise derive. 2: also fix supplied continuous values; this pins down more of the solution, but a rounding error in a supplied value can make the LP infeasible, and the continuous columns are then released and the LP retried with just the integers fixed. */
};
#define N_INT_PARAMS 23
  
/** typedef for cbc callback to monitor the discovery
 * of new integer feasible solutions */
typedef int (CBC_LINKAGE_CB *cbc_incumbent_callback)(void *cbcModel, double obj, int nz, char **vnames, double *x, void *appData);

typedef void(CBC_LINKAGE_CB *cbc_callback)(Cbc_Model *model, int msgno, int ndouble,
  const double *dvec, int nint, const int *ivec,
  int nchar, char **cvec);

/** 
 * \brief CBC cut callback
 *  
 * The CBC cut generation callback
 *
 * \param osiSolver an OsiSolverInterface object with the problem and the fractional solution
 *        please note that if pre-processing is on then the number of variables and constraints 
 *        in this problem will be smaller than the dimensions of the initial problem. if keepNames
 *        is true than the original variable names will be preseved to ease the mapping of the
 *        pre-processed variables and the original ones.
 *
 * \param osiCuts an OsiCuts object, where cuts should be added.
 *
 * \param appData optional pointer to an object contained some original problem informatio that
 *        can be filled by the user.
 *
 * \param level The level of the search tree node.
 *
 * \param pass How many times the cut generator was already invoked in this search tree node.
 *
 **/
typedef void(CBC_LINKAGE_CB *cbc_cut_callback)(void *osiSolver, void *osiCuts, void *appdata, int level, int pass);

/** Current version of Cbc */
CBCLIB_EXPORT const char *CBC_LINKAGE Cbc_getVersion(void);

/** Build info */
CBCLIB_EXPORT void CBC_LINKAGE Cbc_getBuildInfo(char *str);

/** \name Problem creation and modification routines */

/** @brief Creates an empty problem */
CBCLIB_EXPORT Cbc_Model *CBC_LINKAGE
Cbc_newModel(void);

/** @brief Sets problem name.
   *
   * @param model problem object
   * @param array string with problem name
   **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_setProblemName(Cbc_Model *model, const char *array);

/** @brief activates/deactivates name indexes
 *
 * When name indexes are active column/row indexes can be queried fast. 
 *
 * @param model problem object
 * @param store: 1 maintain indexes of column and constraints names for searching indexes, 0 not
 **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_storeNameIndexes(Cbc_Model *model, char _store);

/** @brief Creates a new column
  *
  * Creates a new column (variable)
  *
  * @param model problem object
  * @param name variable name
  * @param lb column lower bound
  * @param ub column upper bound
  * @param obj objective function coefficient
  * @param isInteger 1 if variable is integral, 0 otherwise
  * @param nz number of rows (constraints) where this column appears, can be 0 if constraints will be added later
  * @param rows index of rows where this column appears, NULL if rows will be added later
  * @param coefs coefficients that this column appears in its rows, NULL if rows will be added later
  ***/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_addCol(Cbc_Model *model, const char *name, double lb,
  double ub, double obj, char isInteger,
  int nz, int *rows, double *coefs);


/** @brief Deletes some columns
  *
  *  Deletes some columns (variables)
  *
  *  @param model problem object
  *  @param numCols number of columns that will be deleted
  *  @param cols Vector with indexes of columns that will be deleted 
  * */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_deleteCols(Cbc_Model *model, int numCols, const int cols[]);

/** @brief Adds a new row 
  *
  *  Adds a new row (linear constraint) to the problem
  *
  *  @param model problem object
  *  @param name constraint name
  *  @param nz number of variables with non-zero coefficients in this row
  *  @param cols index of variables that appear in this row
  *  @param coefs coefficients that that variables appear
  *  @param sense constraint sense: L if <=, G if >=, E if =, R if ranged and N if free
  *  @param rhs right hand size
  * */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_addRow(Cbc_Model *model, const char *name, int nz,
  const int *cols, const double *coefs, char sense, double rhs);


/** @brief Adds a lazy constraint
 *
 *  This method adds a lazy constraint, i.e. a constraint
 *  that will be included in the model only after the first
 *  integer solution violating it is generated. 
 *
 **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_addLazyConstraint(Cbc_Model *model, int nz,
  int *cols, double *coefs, char sense, double rhs);

/** @brief Deletes some rows
 *
 *  Deletes some rows from the model
 *
 *  @param model problem object
 *  @param numRows number of rows
 *  @param rows rows to be deleted
 * */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_deleteRows(Cbc_Model *model, int numRows, const int rows[]);

/** @brief Add SOS constraints to the model using row-order matrix */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_addSOS(Cbc_Model *model, int numRows, const int *rowStarts,
  const int *colIndices, const double *weights, const int type);

/** @brief Queries the number os SOS objects */
CBCLIB_EXPORT int CBC_LINKAGE Cbc_numberSOS(Cbc_Model *model);

/** Loads a problem (the constraints on the
    rows are given by lower and upper bounds). If a pointer is NULL then the
    following values are the default:
        <ul>
        <li> <code>colub</code>: all columns have upper bound infinity
        <li> <code>collb</code>: all columns have lower bound 0
        <li> <code>rowub</code>: all rows have upper bound infinity
        <li> <code>rowlb</code>: all rows have lower bound -infinity
        <li> <code>obj</code>: all variables have 0 objective coefficient
        </ul>

     The constraint matrix is given in standard compressed sparse column
     (without gaps).
       <ul>
       <li> <code>start[i]</code> stores the starting index of the ith column
       <li> <code>index[k]</code> stores the row index of the kth nonzero element
       <li> <code>value[k]</code> stores the coefficient of the kth nonzero element
       </ul>
  */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_loadProblem(Cbc_Model *model, const int numcols, const int numrows,
  const CoinBigIndex *start, const int *index,
  const double *value,
  const double *collb, const double *colub,
  const double *obj,
  const double *rowlb, const double *rowub);

/** @brief Set the name of a column 
  *
  * @param model problem object 
  * @param iColumn column index
  * @param column name
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setColName(Cbc_Model *model, int iColumn, const char *name);

/** @brief Set the name of a row 
  *
  * @param model problem object 
  * @param iRow row index
  * @param name row name
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setRowName(Cbc_Model *model, int iRow, const char *name);

/** @brief Sets optimization direction
  *
  * @param model problem object 
  * @param sense: direction of optimization (1 - minimize, -1 - maximize, 0 - ignore)
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setObjSense(Cbc_Model *model, double sense);

/** @brief Set the lower bound of a single constraint 
  *
  * @param model problem object 
  * @param index row index
  * @param value new row lower bound
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setRowLower(Cbc_Model *model, int index, double value);

/** @brief  Set the upper bound of a single constraint 
  *
  * @param model problem object 
  * @param index row index
  * @param value new row upper bound
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setRowUpper(Cbc_Model *model, int index, double value);

/** @brief  Sets the RHS of a constraint
  *
  * @param model problem object 
  * @param row row index
  * @param rhs value of the new RHS
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setRowRHS(Cbc_Model *model, int row, double rhs);

/** @brief Set the objective coefficient of a single variable 
  *
  * @param model problem object 
  * @param index variable index
  * @param value new objective function coefficient for this variable
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setObjCoeff(Cbc_Model *model, int index, double value);

/** @brief Set the lower bound of a single variable 
  *
  * @param model problem object 
  * @param index variable index
  * @param value variable lower bound
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setColLower(Cbc_Model *model, int index, double value);

/** @brief Set the upper bound of a single variable 
  *
  * @param model problem object 
  * @param index variable index
  * @param value new variable upper bound
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setColUpper(Cbc_Model *model, int index, double value);

/** @brief Set this variable to be continuous 
  *
  * @param model problem object 
  * @param iColumn column index
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setContinuous(Cbc_Model *model, int iColumn);

/** @brief Set this variable to be integer 
  *
  * @param model problem object 
  * @param iColumn column index
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setInteger(Cbc_Model *model, int iColumn);
  
/** @brief Change matrix coefficients
  *
  * @param model problem object
  * @param row row index
  * @param column column index
  * @param newValue new value of the coefficient
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_modifyCoefficient(Cbc_Model *model, int row, int column, double newValue);
  
/** @brief Frees memory of model object 
  *
  * @param model problem object */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_deleteModel(Cbc_Model *model);

/** @brief Enter initial feasible solution 
  *
  * Enter an initial feasible solution. Only the non-zero main 
  * binary/integer decision variables need to be informed. 
  * Auxiliary and/or continuous variables are computed 
  * automatically.
  * 
  * @param model problem object 
  * @param count number of variables
  * @param colNames names of variables
  * @param colValues variable values
  *
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setMIPStart(Cbc_Model *model, int count, const char **colNames, const double colValues[]);

/** @brief Enter initial feasible solution 
  *
  * Enter an initial feasible solution. Only the non-zero main 
  * binary/integer decision variables need to be informed. 
  * Auxiliary and/or continuous variables are computed 
  * automatically. Same as setMIPStart but using variable indexes.
  * 
  * @param model problem object 
  * @param count number of variables
  * @param colIdxs indexes of variables
  * @param colValues variable values
  *
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setMIPStartI(Cbc_Model *model, int count, const int colIdxs[], const double colValues[]);

/** @brief Reads an initial feasible solution from a file
  *
  * Reads an initial feasible solution from a file. The file format
  * is the same used as output by CBC. In the case of a Mixed-Integer
  * Linear Program only the non-zero integer/binary variables need to 
  * be informed.
  *
  * @param model problem object 
  * @param fileName problem object 
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_readMIPStart(Cbc_Model *model, const char fileName[]);

/** @brief Creates a copy of the current model 
  *
  * @param model problem object 
  * @return model copy
  **/
CBCLIB_EXPORT Cbc_Model *CBC_LINKAGE
Cbc_clone(Cbc_Model *model);

/** @brief Clears the current solution
  *
  * Discards the current solution, putting the model to an unsolved state.
  *
  * @param model problem object 
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_reset(Cbc_Model *model);

/** \name Routines to query problem contents
*/

/** @brief Queries problem name 
  *
  * @param model problem object
  * @param maxNumberCharacters space in string array
  * @param array string where problem name will be saved
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_problemName(Cbc_Model *model, int maxNumberCharacters, char *array);

/** @brief Number of nonzero elements in constraint matrix 
  *
  * @param model problem object
  * @return number of non-zero entries in constraint matrix
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getNumElements(Cbc_Model *model);

/** @brief Number of variables in the model 
 *
  * @param model problem object
  * @return number of columns (variables)
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getNumCols(Cbc_Model *model);

/** @brief Number of integer variables in the model 
  *
  * @param model problem object
  * @return number of integer variables in this model
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getNumIntegers(Cbc_Model *model);

/** @brief Number of constraints in the model 
  * @param model problem object
  * @return number of rows (constraints) in the model
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getNumRows(Cbc_Model *model);

/** @brief Queries row name 
  *
  * @param model problem object 
  * @param row index
  * @param name string where row name will be stored
  * @param string where row name will be stored
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_getRowName(Cbc_Model *model, int iRow, char *name, size_t maxLength);

/** @brief Queries column name
  *
  * @param model problem object 
  * @param iColumn column index
  * @param name where name will be stored
  * @param maxLength maximum length of name string
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_getColName(Cbc_Model *model, int iColumn, char *name, size_t maxLength);

/** @brief searches columns by name and returns its index
 *
 * call Cbc_storeNameIndexes to enable search by name
 *
 * @param model problem object
 * @param name column (variable) name
 * @return column index or -1 if not found
 **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getColNameIndex(Cbc_Model *model, const char *name);

/** @brief searches rows by name and returns its index
 *
 * call Cbc_storeNameIndexes to enable search by name
 *
 * @param model problem object
 * @param name row (constraint) name
 * @return row index or -1 if not found
 **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getRowNameIndex(Cbc_Model *model, const char *name);

/** @brief Number of non-zero entries in a row 
  *
  * @param model problem object 
  * @param row row index
  * @return number of non-zero entries in row
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getRowNz(Cbc_Model *model, int row);

/** @brief Indices of variables that appear on a row 
  *
  * @param model problem object 
  * @param row row index
  * @return vector with indexes of columns that appear on this row
  **/
CBCLIB_EXPORT const int *CBC_LINKAGE
Cbc_getRowIndices(Cbc_Model *model, int row);

/** @brief Coefficients of variables that appear on this row 
  *
  * @param model problem object 
  * @param row row index
  * @return coefficients of variables that appear on this row
  **/
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_getRowCoeffs(Cbc_Model *model, int row);

typedef struct {
  int nz;
  const int *idx;
  const double *coef;
  double rhs;
  double lb;
  double ub;
  char sense;
} Cbc_Row;

/** @brief Queries row (constraint) information 
 *
 * @param model problem object
 * @param rowIdx row index
 * @return a Cbc_Row structure, with all the row information
 **/
CBCLIB_EXPORT Cbc_Row CBC_LINKAGE Cbc_getRow( Cbc_Model *model, int rowIdx );

/** @brief Number of non-zero entries in a column 
  *
  * @param model problem object 
  * @param col column index
  * @return numbef of rows that this column appears
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getColNz(Cbc_Model *model, int col);

/** @brief Indices of rows that a column appears 
  *
  * @param model problem object 
  * @param col column index
  * @return indices of rows that this column appears
  **/
CBCLIB_EXPORT const int *CBC_LINKAGE
Cbc_getColIndices(Cbc_Model *model, int col);

/** @brief Coefficients that a column appear in rows 
  *
  * @param model problem object 
  * @param col column index
  * @return coefficients of this column in rows
  **/
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_getColCoeffs(Cbc_Model *model, int col);

typedef struct {
  int nz;
  const int *idx;
  const double *coef;
  double lb;
  double ub;
  char integer;
} Cbc_Column;

/** @brief Queries column (variable information
 *
 * @param model problem object
 * @param idx column index
 * @return column information in a Cbc_Column structure
 **/
CBCLIB_EXPORT Cbc_Column CBC_LINKAGE
Cbc_getColumn(Cbc_Model *model, int colIdx );



/** @brief Right hand side of a row 
  *
  * @param model problem object 
  * @param row row index
  * @return row right hand side
  **/
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getRowRHS(Cbc_Model *model, int row);

/** @brief Upper bound of ranged constraint
  *
  * @param model problem object 
  * @param row row index
  * @return row upper bound
  **/
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getRowUB(Cbc_Model *model, int row);

/** @brief Lower bound of ranged constraint
  *
  * @param model problem object 
  * @param row row index
  * @return row lower bound
  **/
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getRowLB(Cbc_Model *model, int row);




/** @brief Sense of a row 
  * 
  * @param model problem object 
  * @param row row index
  * @return row sense: E for =, L for <=, G for >= and R for ranged row
  **/
CBCLIB_EXPORT char CBC_LINKAGE
Cbc_getRowSense(Cbc_Model *model, int row);

/** @brief Direction of optimization 
  *
  * @param model problem object 
  * @return Direction of optimization (1 - minimize, -1 - maximize, 0 - ignore) 
  **/
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getObjSense(Cbc_Model *model);

/** @brief Constraint lower bounds 
  *
  * @param model problem object 
  * @return vector with lower bounds of constraints
  **/
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_getRowLower(Cbc_Model *model);

/** @brief Constraint upper bounds 
 *
 * @param model problem object 
 * @return constraint upper bounds
 **/
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_getRowUpper(Cbc_Model *model);

/** @brief Objective function coefficients vector
  *
  * @param model problem object 
  * @return vector with coefficients of variables in the objective function
  **/
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_getObjCoefficients(Cbc_Model *model);

/** @brief Queries the objective function coefficient of one variable
  *
  * @param model problem object 
  * @param colIdx column index
  * @return objective function coefficient of the variable
  **/
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getColObj(Cbc_Model *model, int colIdx);

/** @brief Variable lower bounds 
  *
  * @param model problem object 
  * @return vector with lower bounds of variables
  **/
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_getColLower(Cbc_Model *model);

/** @brief Queries the lower bound of one variable
  *
  * @param model problem object 
  * @param colIdx column index
  * @return lower bound of the variable
  **/
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getColLB(Cbc_Model *model, int colIdx);


/** @brief Variable upper bounds 
  *
  * @param model problem object 
  * @return vector with column upper bounds
  **/
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_getColUpper(Cbc_Model *model);

/** @brief Queries the upper bound of one variable
  *
  * @param model problem object 
  * @param colIdx column index
  * @return upper bound of the variable
  **/
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getColUB(Cbc_Model *model, int colIdx);


/** @brief Determine whether the i-th variable is restricted to be integral
  * 
  * @param model problem object 
  * @param i variable index
  * @return 1 if variable is integer, 0 otherwise
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_isInteger(Cbc_Model *model, int i);

/** @brief Computes vector of instance features
  *
  * This procedure computes a vector of instance features. This vector can be used in machine
  * learning methods to predict the best parameter settings, for example.
  * 
  * @param model problem object 
  * @param features vector of size Cbc_nFeatures() that will be filled with problem features
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_computeFeatures(Cbc_Model *model, double *features);

/** @brief Returns the number of instance features
  *
  * Returns the number of instance features that can be computed in function
  * Cbc_computeFeatures.
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_nFeatures();

/** @brief Name of the i-th instance features
  *
  * This procedure returns the name of the i-th instance feature that can 
  * be computed in Cbc_computeFeatures.
  *
  * @param model problem object 
  **/
 CBCLIB_EXPORT const char * CBC_LINKAGE
 Cbc_featureName(int i);

/** @brief Returns the conflict graph of the model
 *
 * Returns the conflict graph of the model, if it returns NULL or 
 * if problem modifications were made, you may want to call Cbc_updateConflictGraph
 *
 * @param model problem object
 * @return a CoinConflictGraph object
 **/
CBCLIB_EXPORT const void *CBC_LINKAGE Cbc_conflictGraph( Cbc_Model *model );

/** @brief Updates (or creates, if first time) the conflict graph
 *
 * @param model problem object
 **/
CBCLIB_EXPORT void CBC_LINKAGE Cbc_updateConflictGraph( Cbc_Model *model );

/** \name Routines to load and save problems from disk
*/

/** @brief Read an MPS file from the given filename 
  * 
  * If the file can't be read under the name given, and the name has no
  * extension, ".mps" is added (and ".gz" or ".bz2" if that is what exists),
  * so that a file written by Cbc_writeMps(model, name) reads back.
  *
  * @param model problem object
  * @param fileName file name 
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_readMps(Cbc_Model *model, const char *filename);

/** @brief Read a LP file from the given filename 
  *
  * @param model problem object
  * @param fileName file name 
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_readLp(Cbc_Model *model, const char *filename);

/** @brief Activates the OsiRowCutDebugger with a known reference solution
  *
  * Every cut/bound-fixing generated during the subsequent Cbc_solve() call
  * is checked against \p solution; the search reports a diagnostic (and, in
  * a non-NDEBUG/--debug build, raises a CoinError) as soon as a cut or bound
  * change would exclude it. Use this to identify which cut generator, bound
  * propagation pass, or branching decision incorrectly prunes a known-valid
  * (e.g. certified optimal) solution when Cbc reports a wrong answer.
  *
  * @param model problem object. Must be called after Cbc_readMps/Cbc_readLp
  *        (or the problem has otherwise been fully built) and before
  *        Cbc_solve().
  * @param solution full-length primal solution vector (one entry per
  *        column, in the same order as the model's columns). Only the
  *        integer variables need to be exact; continuous variables are
  *        recomputed by solving the LP relaxation with the integers fixed,
  *        unless \p enforceOptimality is 0.
  * @param enforceOptimality if nonzero (default behaviour), fill in
  *        continuous variable values by solving the LP relaxation with
  *        integers fixed at \p solution's values; if zero, use the
  *        continuous values supplied in \p solution as-is.
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_activateRowCutDebugger(Cbc_Model *model, const double *solution,
  char enforceOptimality);

/** @brief Read the optimal basis for the linear program
  *
  * @param model problem object
  * @param fileName file name 
  * @return returns -1 on file error, 0 if no values, 1 if values.
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_readBasis(Cbc_Model *model, const char *filename);


/** @brief Write an MPS file from the given filename 
  *
  * The file is named fileName.mps, or fileName.mps.gz when CoinUtils was
  * built with zlib.
  *
  * @param model problem object
  * @param fileName file name 
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_writeMps(Cbc_Model *model, const char *filename);

/** @brief Write an LP file from the given filename 
  *
  * @param model problem object
  * @param fileName file name 
  **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_writeLp(Cbc_Model *model, const char *filename);

/** @brief Saves the optimal basis for the linear program
  *
  * @param model problem object
  * @param fileName file name 
  * @param writeValues If writeValues = 1 writes values of structurals (and adds VALUES to end of NAME card), 0 otherwise
  * @param formatType 0 - normal,   1 - extra accuracy,   2 - IEEE hex(later)
  * @return non-zero on IO error
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_writeBasis(Cbc_Model *model, const char *filename, char writeValues, int formatType);


/** @brief If Cbc was built with gzip compressed files support
  *
  * @return 1 if yes, 0 otherwise
  **/
CBCLIB_EXPORT char CBC_LINKAGE
Cbc_supportsGzip();

/** @brief If Cbc was built with bzip2 compressed files support
  *
  * @return 1 if yes, 0 otherwise
  **/
CBCLIB_EXPORT char CBC_LINKAGE
Cbc_supportsBzip2();

/**@name Getting and setting model data
     Note that problem access and modification methods,
       such as getColLower and setColLower,
       are *not valid* after calling Cbc_solve().
       Therefore it is not recommended to reuse a Cbc_Model
       object for multiple solves. A workaround is to call Cbc_clone()
       before solving.
     * */
/*@{*/

/** Provide an initial feasible solution to accelerate branch-and-bound 
     Note that feasibility of the solution is *not* verified.
    */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setInitialSolution(Cbc_Model *model, const double *sol);

/** "Column start" vector of constraint matrix. Same format as Cbc_loadProblem() */
CBCLIB_EXPORT const CoinBigIndex *CBC_LINKAGE
Cbc_getVectorStarts(Cbc_Model *model);
/** "Row index" vector of constraint matrix */
CBCLIB_EXPORT const int *CBC_LINKAGE

Cbc_getIndices(Cbc_Model *model);

/** Coefficient vector of constraint matrix */
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_getElements(Cbc_Model *model);

/** Maximum lenght of a row or column name */
CBCLIB_EXPORT size_t CBC_LINKAGE
Cbc_maxNameLength(Cbc_Model *model);

/*@}*/

/**@name Solver parameters */
/*@{*/

/** Sets a parameter by name.
 *
 * Sets a CBC or CLP parameter by name. Use the same parameter names as
 * the CBC command line (e.g. "cuts", "preprocess", "timelimit",
 * "gomory", "heur", "sec", "maxn", "ratio", etc.).
 *
 * Parameter validation occurs at solve time — invalid names will
 * produce "Unrecognized parameter" messages during Cbc_solve().
 *
 * An LP solve (a model with no integer variables or SOS, a solve with
 * Cbc_setSolveRelax(), Cbc_solveLinearProgram() and Cbc_resolve()) does
 * not run the command parser. Of the parameters set by name it uses
 * primalTolerance, dualTolerance, zeroTolerance, seconds, lpseconds,
 * maxIterations, logLevel, lplogLevel, pertValue and randomSeed, in place
 * of the typed values; it ignores a value that is not a number or is out
 * of range.
 *
 * This is the preferred parameter-setting function. It replaces the
 * need for Cbc_setIntParam/Cbc_setDblParam for most use cases.
 *
 * A command-line action (e.g. "solve", "dualSimplex") is not a parameter
 * and takes no value: an action given a value is not stored, and a
 * warning is printed.
 *
 * @param model problem object
 * @param name parameter name (e.g. "cuts", "sec", "gomory")
 * @param value parameter value as string (e.g. "off", "300", "ifmove")
 * @return 0 on success, 1 if name is NULL/empty or the value is not
 *         stored (see above)
 **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_setParam(Cbc_Model *model, const char *name, const char *value);

/** Gets the current value of a parameter set via Cbc_setParam.
 *
 * @param model problem object
 * @param name parameter name
 * @param value output buffer for the value string
 * @param maxLen maximum length of the output buffer
 * @return 0 if found, 1 if parameter was not previously set
 **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getParam(Cbc_Model *model, const char *name, char *value, int maxLen);

/** Sets a parameter (unvalidated, legacy).
 *
 * Stores the parameter for later use when Cbc_solve() is called.
 * No validation is performed — use Cbc_setParam() instead for
 * immediate validation. An action given a value (e.g. "solve" set to
 * "dualSimplex") is not stored, with a warning, as in Cbc_setParam().
 *
 * @param model problem object
 * @param name parameter name, e.g. cuts
 * @param value parameter value, e.g. off
 * 
 **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setParameter(Cbc_Model *model, const char *name, const char *value);

/** Gets the current value of an integer parameter
 *
 * @param model problem object
 * @param which which integer parameter
 * @return parameter value
 * 
 **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getIntParam(Cbc_Model *model, enum IntParam which);

/** Sets an integer parameter
 *
 * @param model problem object
 * @param which which integer parameter
 * @param val  value
 * 
 **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setIntParam(Cbc_Model *model, enum IntParam which, const int val);

/** Sets a double parameter
 *
 * @param model problem object
 * @param which which integer parameter
 * @param val  value
 * 
 **/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setDblParam(Cbc_Model *model, enum DblParam which, const double val);

/** Gets the current value of a double parameter
 *
 * @param model problem object
 * @param which which double parameter
 * @return parameter value
 * 
 **/
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getDblParam(Cbc_Model *model, enum DblParam which);

/** @brief returns the allowable gap
 *
 * @param model model object
 * @return the maximum allowable gap between the lower bound and the upper bound, when 
 *         the gap decrease to a smaller value the search is concluded
 */
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getAllowableGap(Cbc_Model *model);

/** @brief sets the allowable gap
 *
 * @param model model object
 * @param allowedGap the maximum allowable gap between the lower bound and the upper bound, when 
 *         the gap decrease to a smaller value the search is concluded
 */

CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setAllowableGap(Cbc_Model *model, double allowedGap);

/** returns the allowable fraction gap
 */
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getAllowableFractionGap(Cbc_Model *model);

/** sets the allowable fraction gap
 */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setAllowableFractionGap(Cbc_Model *model, double allowedFracionGap);

/** gets the tolerance for infeasibility in the LP solver
 */
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getPrimalTolerance(Cbc_Model *model);

/** sets the tolerance for infeasibility in the LP solver
 */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setPrimalTolerance(Cbc_Model *model, double tol);

/** gets the tolerance for optimality in the LP solver
 */
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getDualTolerance(Cbc_Model *model);

/** sets the tolerance for optimality in the LP solver
 */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setDualTolerance(Cbc_Model *model, double tol);

/** returns the time limit for the search process
 */
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getMaximumSeconds(Cbc_Model *model);

/** sets the time limit for the search process
 */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setMaximumSeconds(Cbc_Model *model, double maxSeconds);

/** returns the maximum number of nodes that can be explored in the search tree
 */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getMaximumNodes(Cbc_Model *model);

/** sets the maximum number of nodes that can be explored in the search tree
 */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setMaximumNodes(Cbc_Model *model, int maxNodes);

/** returns the maximum number of simplex iterations for LP solves
 */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getMaximumIterations(Cbc_Model *model);

/** sets the maximum number of simplex iterations for LP solves.
 *  Default is INT_MAX (no limit). Applies to Cbc_resolve and Cbc_solveLinearProgram.
 */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setMaximumIterations(Cbc_Model *model, int maxIterations);

/** returns solution limit for the search process
 */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getMaximumSolutions(Cbc_Model *model);

/** sets a solution limit as a stopping criterion 
 */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setMaximumSolutions(Cbc_Model *model, int maxSolutions);

/** returns the current log leven
 */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getLogLevel(Cbc_Model *model);

/** sets the log level
 */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setLogLevel(Cbc_Model *model, int logLevel);

/** returns the cutoff
 */
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getCutoff(Cbc_Model *model);

/** sets the cutoff
 */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setCutoff(Cbc_Model *model, double cutoff);

/** Sets the initial LP method; does not select the reoptimization method.
 */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setLPmethod(Cbc_Model *model, enum LPMethod lpm );

/** Selects the algorithm for later Cbc_resolve()/Cbc_solveLinearProgram()
 * calls and ordinary MIP resolve() calls. Can be changed between solves.
 * Equivalent to Cbc_setParameter(model, "reoptMethod", "primal"), etc.,
 * and the cbc command line's -reoptMethod. Does not change the initial LP.
 *
 * Optional phase-specific overrides are available through Cbc_setParameter():
 *   "reoptPertValue": "-1" (inherit, default), "100" (off), or a Clp value.
 *   "reoptPresolve": "auto" (inherit, normally off), "off", or "on".
 * Existing tolerances, DualPivot and PSI remain applicable. Barrier always
 * crosses over so subsequent resolves have a basis. Invalid values are
 * diagnosed; Cbc_setParam() returns nonzero instead of aborting.
 */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setReoptMethod(Cbc_Model *model, enum ReoptMethod method);

/**
 * gets type of dual reductions to use when solving the LP
*/
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getDualReductionsType(Cbc_Model *model);

/**
 * sets whether not to use dual reductions when solving the LP
*/
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setDualReductionsType(Cbc_Model *model, enum LPReductions red);

/** Returns a pointer to the OsiClpSolverInterface object 
 * containing the problem
 */
CBCLIB_EXPORT void * CBC_LINKAGE
Cbc_getSolverPtr(Cbc_Model *model);


/** sets which pivotting method should be used in the dual simplex
 */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_setDualPivot(Cbc_Model *model, enum DualPivot dp );

/*@}*/
/**@name Message handling.  */
/*@{*/
/** Pass in Callback function.
     Message numbers up to 1000000 are Clp, Coin ones have 1000000 added */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_registerCallBack(Cbc_Model *model,
  cbc_callback userCallBack);

/** Unset Callback function */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_clearCallBack(Cbc_Model *model);

/** @brief adds a callback to generate cutting planes
 *
 * @param model mip model
 * @param cutcb cut callback function
 * @param name cut generator name
 * @param appData optional pointer to some additional information that the cut generator may need
 * @param howOften 1 if the cut generator should be called at every node, > 1 at every howOften nodes negative
 *        values have the same meaning but in this case the cut generator may be disable if not bound improvement
 *        was obtained with these cuts. -99 for cut generators that will be called only at the root node
 * @param atSolution if the cut generator must to be called also when an integer solution if found (=1) or zero otherwise
 **/
CBCLIB_EXPORT void CBC_LINKAGE Cbc_addCutCallback( 
    Cbc_Model *model, 
    cbc_cut_callback cutcb, 
    const char *name, 
    void *appData, 
    int howOften,
    char atSolution );

/** Why a search-progress event was sent */
typedef enum {
  CBC_PROGRESS_INCUMBENT = 0, /*!< a better integer solution was found */
  CBC_PROGRESS_BOUND = 1,     /*!< the dual bound improved significantly (see parameter progressMinChange) */
  CBC_PROGRESS_TICK = 2,      /*!< heartbeat: nothing changed for progressInterval seconds */
  CBC_PROGRESS_FINAL = 3      /*!< the search ended */
} Cbc_ProgressKind;

/** Snapshot of the search, valid only during the callback. Values are in the
 * problem's own objective sense (maximisation problems are not negated).
 * struct_size is set by Cbc to sizeof(Cbc_ProgressInfo) so that fields can be
 * appended later: read a field only if it lies within struct_size. */
typedef struct Cbc_ProgressInfo {
  int struct_size;
  int kind;             /*!< a Cbc_ProgressKind */
  double seconds;       /*!< time since the search started */
  double primal;        /*!< best solution value; valid if has_incumbent */
  double dual;          /*!< best proven bound; valid if has_bound */
  double gap;           /*!< |primal-dual| / max(|primal|,|dual|); 1 if either is missing */
  int nodes;            /*!< branch-and-bound nodes processed */
  int has_incumbent;
  int has_bound;
  const char *source;   /*!< "rootLP", "cutpass", "bound", "node", "tick", "final", or the name of the heuristic that found the incumbent */
} Cbc_ProgressInfo;

/** callback for search progress. Calls are serialised (never concurrent), also
 * with threads and with the incumbent callback, and come from whichever thread
 * triggered them: return quickly, and do not call back into the model except
 * for read-only queries. Return 0 to continue; a nonzero value asks Cbc to stop
 * the search as soon as possible: Cbc_status() is then 1 (stopped) and
 * Cbc_secondaryStatus() is 5 (user event); the best solution found so far is kept.
 * Use the info (time, nodes, primal/dual/gap, has_incumbent) to implement any
 * stopping rule.
 * Events: every incumbent, every significant dual bound improvement
 * (parameter progressMinChange, default 1e-4), a heartbeat after progressInterval
 * seconds without either (default 1, 0 disables), and a final one.
 * Cbc_runSppGrasp() also emits progress: only validated integer incumbents
 * are reported, without a dual bound; heartbeat and stop requests are handled
 * at heuristic checkpoints. During this call, use info->primal for the live
 * objective: solution queries on model still refer to the previous result.
 * After the call, Cbc_bestSolution() returns the retained solution. If
 * progress was enabled before Cbc_strengthenModel(), the clock includes that
 * preparation; otherwise it starts with Cbc_runSppGrasp(). A later Cbc_solve()
 * can continue the CSV timeline if the model and clock mode remain unchanged. */
typedef int(CBC_LINKAGE_CB *cbc_progress_info_callback)(Cbc_Model *model, const Cbc_ProgressInfo *info, void *appData);

/** Registers the search progress callback (NULL removes it). Tune it with
 * Cbc_setParameter(model, "progressMinChange", "1e-3") and
 * Cbc_setParameter(model, "progressInterval", "0.5"). */
CBCLIB_EXPORT void CBC_LINKAGE Cbc_setProgressCallback(
  Cbc_Model *model, cbc_progress_info_callback cb, void *appData);

/** callback to monitor new incumbent solutions **/
CBCLIB_EXPORT void CBC_LINKAGE Cbc_addIncCallback(
    Cbc_Model *model, cbc_incumbent_callback inccb, 
    void *appData );

/*@}*/

/**@name Solving the model */
/*@{*/

/** @brief Solves the model with CBC
   *
   * @param model problem object
   * @return execution status, for MIPs: 
   *   -1 before branchAndBound 
   *   0  finished - check isProvenOptimal or isProvenInfeasible to see if solution found (or check value of best solution) 
   *   1  stopped - on maxnodes, maxsols, maxtime 
   *   2  difficulties so run was abandoned 
   *   5  event user programmed event occurred
   **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_solve(Cbc_Model *model);

/** @brief Solves only the linear programming relaxation
 *
 * @param model problem object
 * @return execution status
 *   0  optimal
 *   1  incomplete search (stopped on time, iterations)
 *   2  infeasible
 *   3  unbounded
 **/
/** Solves the LP relaxation (or re-solves after modifications).
 *
 * Always operates directly on the OsiClpSolverInterface/CbcModel stored in
 * the C interface (never a copy), so the optimal basis it produces remains
 * available for later reoptimization (e.g. via Cbc_resolve()).
 *
 * If a basis is already available (from a previous solve), this is a fast
 * warm-start reoptimization (OsiSolverInterface::resolve()) -- in that case
 * Cbc_setReoptMethod()/reoptMethod selects the algorithm; the initial LP
 * method (Cbc_setLPmethod()) has no effect on this path.
 *
 * Otherwise this performs a full "cold" initial solve, using
 * CbcSolver::runSolveContinuous()/applyLpMethod() -- the same machinery
 * used by the `cbc` command line's -initialSolve/-dualSimplex/-primalSimplex/
 * -barrier actions -- so the configured LP method
 * (Cbc_setLPmethod()/lpMethod parameter: dual, primal, barrier, auto, racing,
 * recommend) is fully honored, including the racing (parallel) and
 * ML-recommended configurations.
 *
 * Only solves (or resolves) the LP relaxation as given -- it does not
 * perform any bound-tightening/preprocessing of the model (see
 * INT_PARAM_LP_FAST_PREPROCESS, now deprecated/no-op).
 *
 * Respects time limit, iteration limit, tolerances, dual pivot algorithm,
 * and log level from the current parameters, including those set by name
 * (see Cbc_setParam()).
 *
 * @param model problem object
 * @return 0=optimal, 1=stopped, 2=infeasible, 3=unbounded, -1=not solved
 *   (no problem loaded, or the reoptimization settings were rejected;
 *   Cbc_isAbandoned() is then true for an empty model)
 **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_solveLinearProgram(Cbc_Model *model);

/** Re-solves the LP using the current basis (warm start).
 *
 * This is the fast path for reoptimization after bound changes,
 * adding/removing rows, or modifying coefficients: it reuses the current
 * basis for simplex. Cbc_setReoptMethod()/reoptMethod controls this path,
 * independently of the initial LP method. Barrier uses crossover to create
 * a new basis, rather than warm-starting the interior-point iteration.
 *
 * Like Cbc_solveLinearProgram(), respects the configured log level: at
 * INT_PARAM_LOG_LEVEL >= 1 a modern progress table is printed for this
 * reoptimization too (note this means logging is verbose if resolve is
 * called many times in a tight loop -- set the log level to 0 to silence it).
 *
 * If no basis is available, falls back to Cbc_solveLinearProgram(), which
 * performs a full cold-start solve honoring the configured LP method.
 *
 * @param model problem object
 * @return 0=optimal, 1=stopped, 2=infeasible, 3=unbounded, -1=error
 **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_resolve(Cbc_Model *model);



/** @brief This is a pre-processing that tries to 
 * strengthen set packing constraints. Dominated constraints are 
 * removed. */
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_strengthenPacking(Cbc_Model *model);

/** @brief This is a pre-processing that tries to 
 * strengthen a set of set packing constraints. Dominated constraints are 
 * removed. 
 * @param model problem object
 * @param n number of rows
 * @param rows rows indices
 * */
 
CBCLIB_EXPORT void CBC_LINKAGE
Cbc_strengthenPackingRows(Cbc_Model *model, size_t n, const size_t rows[]);

/** @brief Runs MILP-based bound propagation on the model, in place.
 *
 * Tightens variable bounds using the constraint structure (the same
 * bound-tightening routine used internally by the `cbc` command line's
 * `-doBoundPropagation` action and, before every root LP solve, by
 * `-preRootLPStrenghtening`), at the default "milpbt" aggression level
 * (singleton-row tightening followed by MILP bound propagation, iterated
 * up to the default round limit). Operates directly on the model's own
 * solver -- not a copy -- so bounds tightened here persist for later
 * calls (Cbc_solveLinearProgram(), Cbc_solve(), ...).
 *
 * @param model problem object
 * @return 0 = bounds tightened (or nothing to tighten) successfully,
 *         1 = infeasibility was proved while propagating bounds
 **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_propagateBounds(Cbc_Model *model);

/** Apply configured pre-root strengthening in place without solving an LP.
 * Rows can be deleted or merged, but columns retain their indices.
 * Configure stages with Cbc_setParameter(), as on the command line.
 * Returns 0 on success, 1 if infeasibility is proved, -1 on error. */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_strengthenModel(Cbc_Model *model);

/** As Cbc_strengthenModel(), also writing the index of each original row
 * after strengthening, or -1 if that row was deleted. rowMap must have room
 * for at least the number of rows before the call. Added rows have no original
 * index. The map describes this call only and is invalidated by later model
 * edits. Returns -1 without modifying the model if the buffer is too small. */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_strengthenModelWithRowMapping(Cbc_Model *model, int *rowMap, int rowMapSize);

/** Run SppGrasp without solving an LP, using the configured sppGrasp
 * parameters and threads. A validated improving integer solution is made
 * available through Cbc_bestSolution() and retained for a later Cbc_solve().
 * Set randomCbcSeed with Cbc_setParameter() to control restart streams.
 * If not set, an explicitly set INT_PARAM_RANDOM_SEED is used; otherwise 42.
 * Seed 0 uses the time of day, and -1 uses the default.
 * Returns 1 if an improving solution was found, 0 if none was found or
 * the model is inapplicable, and -1 for an unsupported model or error.
 * A sparse MIP start is checked with omitted columns set to zero; an infeasible
 * or incomplete start is retained for a later solve. A feasible initial
 * solution or MIP start is retained unless the heuristic improves it.
 * The next Cbc_solve() skips duplicate original-model SppGrasp passes.
 * Finding a solution does not prove optimality. */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_runSppGrasp(Cbc_Model *model);

/*@}*/

/**@name Accessing the solution and optimization status */
/*@{*/

/** @brief Best feasible solution vector 
  *
  * @param model problem object
  * @return vector with best solution found
  **/
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_getColSolution(Cbc_Model *model);


/** @brief Checks feasibility of one solution
  *
  * @param model problem object
  * @param x solution vector
  * @param maxViolRow pointer to double where max violation in rows will be stored
  * @param rowIdx pointer to integer where index of most violated row will be stored
  * @param maxViolCol pointer to double where max violation in columns will be stored
  * @param colIdx pointer to integer where index of most violated column will be stored
  * @return 1 if feasible, 0 otherwise
  **/
CBCLIB_EXPORT char CBC_LINKAGE
Cbc_checkFeasibility(Cbc_Model *model, const double x[],
    double *maxViolRow, int *rowIdx, 
    double *maxViolCol, int *colIdx);

/** @brief Best known bound on the optimal objective value 
  *
  * @param model problem object
  * @return best possible cost (lower bound)
  **/
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getBestPossibleObjValue(Cbc_Model *model);

/** @brief Best integer feasible solution 
  *
  * Best integer feasible solution or NULL if no integer feas sol found 
  *
  * @param model problem object
  * @return vector with the best solution found or NULL if no feasible solution was found
  **/
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_bestSolution(Cbc_Model *model);

/** @brief number of integer feasible solution saved
  *
  * @param model problem object 
  * @return number of saved solutions
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_numberSavedSolutions(Cbc_Model *model);

/** @brief Vector with the i-th saved solution
  * 
  * @param model problem object 
  * @param whichSol index of the solution to be retrieved
  * @return vector with integer feasible solution
  **/
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_savedSolution(Cbc_Model *model, int whichSol);

/** @brief Cost of the whichSol solution
  *
  * @param model problem object 
  * @param whichSol solution index
  * @return solution cost
  **/
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_savedSolutionObj(Cbc_Model *model, int whichSol);

/** @brief Queries vector of reduced costs
  *
  * @param model problem object
  * @return reduced cost vector
  **/
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_getReducedCost(Cbc_Model *model);

/** @brief Queries vector of row prices (values for dual variables)
  *
  * @param model problem object
  * @return reduced cost vector
   */
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_getRowPrice(Cbc_Model *model);

/** If optimization was abandoned due to numerical difficulties
  *
  * @param model problem object 
  * @returns 1 if numerical difficulties interrupted the optimization, 0 otherwise
  * */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_isAbandoned(Cbc_Model *model);

/** @brief If the optimal solution was found 
  *
  * @param model problem object 
  * @return 1 if optimal solution was found, 0 otherwise
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_isProvenOptimal(Cbc_Model *model);

/** @brief If infeasibility was proven
  *
  * If model is infeasible, please note that infeasibility can also be declared 
  * if cutoff is informed and no solution better than the cutoff exists.
  *
  * @param model problem object 
  * @return 1 if model is infeasible, 0 otherwise
  **/
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_isProvenInfeasible(Cbc_Model *model);

/** @brief Is continuous model unbounded ?
    *
    * @param model problem object 
    * @return 1 if model is unbounded, 0 otherwise
    * */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_isContinuousUnbounded(Cbc_Model *model);

/** Objective value of best feasible solution 
  *
  * @param model problem object
  * @return cost of the best solution found
  * */
CBCLIB_EXPORT double CBC_LINKAGE
Cbc_getObjValue(Cbc_Model *model);

/** @brief Final optimization status
  *
  * Returns the optimization status of MIP models. For more info check function
  * isProvenOptimal, isProvenInfeasible, etc. Check also secondary status.
  * Possible status are:
  *
  * -1 before branchAndBound
  * 0 finished - check isProvenOptimal or isProvenInfeasible to see if solution found (or check value of best solution)
  * 1 stopped - on maxnodes, maxsols, maxtime
  * 2 execution abandoned due to numerical dificulties
  * 5 user programmed interruption
  *
  * @param model problem object 
  * @return problem status
  */
CBCLIB_EXPORT int CBC_LINKAGE Cbc_status(Cbc_Model *model);

/** @brief Secondary status of problem
  *
  * Returns additional information regarding the optimization status
  *
  * -1 unset (status_ will also be -1)
  *  0 search completed with solution
  *  1 linear relaxation not feasible (or worse than cutoff)
  *  2 stopped on gap
  *  3 stopped on nodes
  *  4 stopped on time
  *  5 stopped on user event
  *  6 stopped on solutions
  *  7 linear relaxation unbounded
  *  8 stopped on iteration limit
  *
  *  @model problem object 
  *  @return optimization status
  */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_secondaryStatus(Cbc_Model *model);

/** Number of iterations */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getIterationCount(Cbc_Model *model);

/** Node limit reached? */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_isNodeLimitReached(Cbc_Model *model);

/** Time limit reached? */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_isSecondsLimitReached(Cbc_Model *model);

/** Solution limit reached? */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_isSolutionLimitReached(Cbc_Model *model);

/** Are there numerical difficulties (for initialSolve) ? */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_isInitialSolveAbandoned(Cbc_Model *model);

/** Is optimality proven (for initialSolve) ? */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_isInitialSolveProvenOptimal(Cbc_Model *model);

/** Is primal infeasiblity proven (for initialSolve) ? */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_isInitialSolveProvenPrimalInfeasible(Cbc_Model *model);

/** "row" solution
  *  This is the vector A*x, where A is the constraint matrix
  *  and x is the current solution. */
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_getRowActivity(Cbc_Model *model);

 /** Row slack
  *
  *  Returns the vector of row slacks
  *  
  *  @param model problem object
  *  @return vector with row slacks
  * */
CBCLIB_EXPORT const double *CBC_LINKAGE
Cbc_getRowSlack(Cbc_Model *model);



/** Number of nodes explored in B&B tree */
CBCLIB_EXPORT int CBC_LINKAGE
Cbc_getNodeCount(Cbc_Model *model);

/*@}*/

/** \name OsiSolverInterface related routines (used in callbacks) */

/** @brief Creates a new OsiClpSolverInterface and returns a pointer to an OsiSolverInterface object */
CBCLIB_EXPORT void * CBC_LINKAGE
Osi_newSolver();

/** @brief Solves initial LP relaxation */
CBCLIB_EXPORT void CBC_LINKAGE
Osi_initialSolve(void *osi);

/** @brief Reoptimizes linear program  */
CBCLIB_EXPORT void CBC_LINKAGE
Osi_resolve(void *osi);

/** @brief Performs branch and bound */
CBCLIB_EXPORT void CBC_LINKAGE
Osi_branchAndBound(void *osi);


/** @brief Checks if optimization was abandoned */
CBCLIB_EXPORT char CBC_LINKAGE
Osi_isAbandoned(void *osi);

/** @brief Checks if optimal solution was found */
CBCLIB_EXPORT char CBC_LINKAGE
Osi_isProvenOptimal(void *osi);

/** @brief Checks if problem is primal infeasible */
CBCLIB_EXPORT char CBC_LINKAGE
Osi_isProvenPrimalInfeasible(void *osi);

/** @brief Checks if problem is dual infeasible */
CBCLIB_EXPORT char CBC_LINKAGE
Osi_isProvenDualInfeasible(void *osi);

/** @brief Checks if primal objective limit was reached */
CBCLIB_EXPORT char CBC_LINKAGE
Osi_isPrimalObjectiveLimitReached(void *osi);

/** @brief Checks if dual objective limit was reached */
CBCLIB_EXPORT char CBC_LINKAGE
Osi_isDualObjectiveLimitReached(void *osi);

/** @brief Checks if iteration limit was reached */
CBCLIB_EXPORT char CBC_LINKAGE
Osi_isIterationLimitReached(void *osi);

/** @brief Returns number of cols in OsiSolverInterface object */
CBCLIB_EXPORT int CBC_LINKAGE
Osi_getNumCols( void *osi );

/** @brief Returns column name in OsiSolverInterface object */
CBCLIB_EXPORT void CBC_LINKAGE
Osi_getColName( void *osi, int i, char *name, int maxLen );

/** @brief Returns column lower bounds in OsiSolverInterface object */
CBCLIB_EXPORT const double * CBC_LINKAGE
Osi_getColLower( void *osi );

/** @brief Returns column upper bounds in OsiSolverInterface object */
CBCLIB_EXPORT const double * CBC_LINKAGE
Osi_getColUpper( void *osi );

/** @brief Returns integrality information for columns in OsiSolverInterface object */
CBCLIB_EXPORT int CBC_LINKAGE
Osi_isInteger( void *osi, int col );

/** @brief Returns number of rows in OsiSolverInterface object */
CBCLIB_EXPORT int CBC_LINKAGE
Osi_getNumRows( void *osi );

/** @brief Returns number non-zeros in the constraint matrix */
CBCLIB_EXPORT int CBC_LINKAGE
Osi_getNumNz( void *osi );

/** @brief Returns number integer/binary variables */
CBCLIB_EXPORT int CBC_LINKAGE
Osi_getNumIntegers( void *osi );

CBCLIB_EXPORT int CBC_LINKAGE
Osi_getRowNz(void *osi, int row);

/** @brief Indices of variables that appear on a row */
CBCLIB_EXPORT const int *CBC_LINKAGE
Osi_getRowIndices(void *osi, int row);

/** @brief Coefficients of variables that appear on this row 
     *
     * @param model problem object 
     * @param row row index
     * @return coefficients of variables that appear on this row
     **/
CBCLIB_EXPORT const double *CBC_LINKAGE
Osi_getRowCoeffs(void *osi, int row);

/** @brief Right hand side of a row 
     *
     * @param model problem object 
     * @param row row index
     * @return row right hand side
     **/
CBCLIB_EXPORT double CBC_LINKAGE
Osi_getRowRHS(void *osi, int row);

/** @brief Sense a row 
     * @param model problem object 
     * @param row row index
     * @return row sense: E for =, L for <=, G for >= and R for ranged row
     **/
CBCLIB_EXPORT char CBC_LINKAGE
Osi_getRowSense(void *osi, int row);

/** @brief Returns vector with objective function coefficients */
CBCLIB_EXPORT const double * CBC_LINKAGE
Osi_getObjCoefficients();

/** @brief Returns the objective sense: 1 for MIN and -1 for MAX */
CBCLIB_EXPORT double CBC_LINKAGE
Osi_getObjSense();

/** @brief Returns solution vector in OsiSolverInterface object */
CBCLIB_EXPORT const double * CBC_LINKAGE
Osi_getColSolution( void *osi );

/** @brief Returns vector of reduced costs */
CBCLIB_EXPORT const double * CBC_LINKAGE
Osi_getReducedCost( void *osi );

/** @brief Returns of dual variables */
CBCLIB_EXPORT const double *CBC_LINKAGE
Osi_getRowPrice( void *osi );

/** @brief Returns the objective function value */
CBCLIB_EXPORT double CBC_LINKAGE
Osi_getObjValue( void *osi );

/** @brief Sets column upper bound */
CBCLIB_EXPORT void CBC_LINKAGE
Osi_setColUpper (void *osi, int elementIndex, double ub);

/** @brief Sets column upper bound */
CBCLIB_EXPORT void CBC_LINKAGE
Osi_setColLower(void *osi, int elementIndex, double lb);

/** @brief Sets one objective function coefficient */
CBCLIB_EXPORT void CBC_LINKAGE
Osi_setObjCoef(void *osi, int elementIndex, double obj);

/** @brief Sets optimization direction
    *
    * @param osi OsiSolverInterface object
    * @param sense: direction of optimization (1 - minimize, -1 - maximize, 0 - ignore)
    **/
CBCLIB_EXPORT void CBC_LINKAGE
Osi_setObjSense(void *osi, double sense);

/** @brief Sets a variable to integer */
CBCLIB_EXPORT void CBC_LINKAGE
Osi_setInteger(void *osi, int index);

/** @brief Sets a variable to continuous */
CBCLIB_EXPORT void CBC_LINKAGE
Osi_setContinuous(void *osi, int index);

/** @brief Number of non-zero entries in a column 
     *
     * @param model problem object 
     * @param col column index
     * @return numbef of rows that this column appears
     **/
CBCLIB_EXPORT int CBC_LINKAGE
Osi_getColNz(void *model, int col);

/** @brief Indices of rows that a column appears 
     *
     * @param model problem object 
     * @param col column index
     * @return indices of rows that this column appears
     **/
CBCLIB_EXPORT const int *CBC_LINKAGE
Osi_getColIndices(void *model, int col);

/** @brief Coefficients that a column appear in rows 
     *
     * @param model problem object 
     * @param col column index
     * @return coefficients of this column in rows
     **/
CBCLIB_EXPORT const double *CBC_LINKAGE
Osi_getColCoeffs(void *model, int col);

/** @brief Creates a new column
     *
     * Creates a new column (variable)
     *
     * @param osi OsiSolverInterface object
     * @param name variable name
     * @param lb column lower bound
     * @param ub column upper bound
     * @param obj objective function coefficient
     * @param isInteger 1 if variable is integral, 0 otherwise
     * @param nz number of rows (constraints) where this column appears, can be 0 if constraints will be added later
     * @param rows index of rows where this column appears, NULL if rows will be added later
     * @param coefs coefficients that this column appears in its rows, NULL if rows will be added later
     ***/
CBCLIB_EXPORT void CBC_LINKAGE
Osi_addCol(void *osi, const char *name, double lb,
  double ub, double obj, char isInteger,
  int nz, int *rows, double *coefs);

/** @brief Adds a new row 
     *
     *  Adds a new row (linear constraint) to the problem
     *
     *  @param osi OsiSolverInterface object
     *  @param name constraint name
     *  @param nz number of variables with non-zero coefficients in this row
     *  @param cols index of variables that appear in this row
     *  @param coefs cofficients that that variables appear
     *  @param sense constraint sense: L if <=, G if >=, E if =, R if ranged and N if free
     *  @param rhs right hand size
     * */
CBCLIB_EXPORT void CBC_LINKAGE
Osi_addRow(void *osi, const char *name, int nz,
  const int *cols, const double *coefs, char sense, double rhs);

/** @brief Returns the integer tolerance
 **/ 
CBCLIB_EXPORT double CBC_LINKAGE
Osi_getIntegerTolerance(void *osi);

/** @brief Deletes an OsiSolverInterface object */
CBCLIB_EXPORT void CBC_LINKAGE
Osi_deleteSolver( void *osi );

/** @brief Creates (it not yet) the conflict graph  */
CBCLIB_EXPORT void CBC_LINKAGE
Osi_checkCGraph( void *osi );

/** @brief Returns the conflict graph */
CBCLIB_EXPORT const void * CBC_LINKAGE
Osi_CGraph( void *osi );

/** @brief Computes instance features (can be used for machine learning) */
CBCLIB_EXPORT void CBC_LINKAGE
Osi_compute_features(void *solver, double *features);

/** @brief Number of instance features available */
CBCLIB_EXPORT int CBC_LINKAGE
Osi_n_features();

/** @brief Name of feature i */
CBCLIB_EXPORT const char * CBC_LINKAGE
Osi_feature_name(int i);

/*@}*/

/** \name Conflict Graph related routines */

/** @brief Number of nodes in the conflict graph */
CBCLIB_EXPORT size_t CBC_LINKAGE
CG_nodes( void *cgraph );

/** @brief If two nodes are conflicting */
CBCLIB_EXPORT char CBC_LINKAGE
CG_conflicting( void *cgraph, int n1, int n2 );

/** @brief Density of the conflict graph */
CBCLIB_EXPORT double CBC_LINKAGE
CG_density( void *cgraph );


/** structure to store neighbors of a given node in 
 * the conflict graph */
typedef struct {
  size_t n;
  const size_t *neigh;
} CGNeighbors;

/** @brief Returns all nodes conflicting with a node ]
 *
 * Caution: if you want to keep the pointer to the
 * conflicting node list stored, be sure to copy it,
 * after each call the previous pointer contents 
 * may be updated.
 *
 * */
CBCLIB_EXPORT CGNeighbors CBC_LINKAGE
CG_conflictingNodes(Cbc_Model *model, void *cgraph, size_t node);


/*@}*/


/** \name Cgl related routines */


/** @brief Generates cutting planes of a given type
     *
     *  Separates cutting planes from the current linear programming relaxation
     *  and appends them to \p oc.
     *
     *  Any rows and columns still buffered by Cbc_addRow()/Cbc_addCol() are
     *  flushed first, so a freshly built model may be passed directly.
     *
     *  A cutting plane is separated from an LP solution, and for most types it
     *  is a row of the simplex tableau at the current basis -- so if no basis is
     *  available this function solves the relaxation itself before separating.
     *  If that relaxation turns out to be infeasible or unbounded no cuts are
     *  produced, because none exist to be found. A basis that is already present
     *  is used as it stands and never refreshed, so a caller who changes bounds
     *  or the objective after solving and wants cuts for the changed problem
     *  should call Cbc_solveLinearProgram() again first.
     *
     *  Cuts are valid for the problem as \p cbcModel currently stands. Passing a
     *  \p depth greater than zero declares that the bounds in the model are a
     *  node's rather than the original ones, and the cuts are then valid only at
     *  that node.
     *
     *  @param cbcModel problem object
     *  @param ct cut type
     *  @param oc an OsiCuts object where cuts will be stored
     *  @param depth current tree depth; 0 means the root. Generators use this to
     *         choose limits and tolerances, and a non-zero value marks the cuts
     *         as node-local rather than globally valid
     *  @param pass cut pass number
     * */
CBCLIB_EXPORT void CBC_LINKAGE Cbc_generateCuts( Cbc_Model *cbcModel, enum CutType ct, void *oc, int depth, int pass );

/*@}*/


/** \name OsiCuts related routines (used in callbacks) */

/** Creates a new cut pool and returns its pointer */
CBCLIB_EXPORT void * CBC_LINKAGE 
OsiCuts_new();

/** adds a row cut (used in callback) */
CBCLIB_EXPORT void CBC_LINKAGE 
OsiCuts_addRowCut( void *osiCuts, int nz, const int *idx, const double *coef, char sense, double rhs );

/** adds a row cut (used in callback), stating that this is a globally valid cut */
CBCLIB_EXPORT void CBC_LINKAGE 
OsiCuts_addGlobalRowCut( void *osiCuts, int nz, const int *idx, const double *coef, char sense, double rhs );

/** Returns the number of row cuts stored */
CBCLIB_EXPORT int CBC_LINKAGE 
OsiCuts_sizeRowCuts( void *osiCuts );

/** Returns the number of row cuts stored */
CBCLIB_EXPORT int CBC_LINKAGE 
OsiCuts_nzRowCut( void *osiCuts, int iRowCut );

/** Returns the variable indexes in a row cut */
CBCLIB_EXPORT const int * CBC_LINKAGE 
OsiCuts_idxRowCut( void *osiCuts, int iRowCut );

/** Returns the variable coefficients in a row cut */
CBCLIB_EXPORT const double * CBC_LINKAGE 
OsiCuts_coefRowCut( void *osiCuts, int iRowCut );

/** Returns the variable coefficients in a row cut */
CBCLIB_EXPORT double CBC_LINKAGE 
OsiCuts_rhsRowCut( void *osiCuts, int iRowCut );

/** Returns the sense of a row cut */
CBCLIB_EXPORT char CBC_LINKAGE 
OsiCuts_senseRowCut( void *osiCuts, int iRowCut );

/** Deletes a cut pool */
CBCLIB_EXPORT void CBC_LINKAGE 
OsiCuts_delete( void *osiCuts );



/*@}*/

#ifdef __cplusplus
}
#endif
#endif

/* vi: softtabstop=2 shiftwidth=2 expandtab tabstop=2
*/
