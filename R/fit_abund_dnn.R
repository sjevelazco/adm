#' Fit and validate Deep Neural Network model
#'
#' @param data tibble or data.frame. Database with response, predictors, and partition values
#' @param response character. Column name with species abundance.
#' @param predictors character. Vector with the column names of quantitative predictor variables (i.e. continuous variables). Usage predictors = c("temp", "precipt", "sand")
#' @param predictors_f character. Vector with the column names of qualitative predictor variables (i.e. ordinal or nominal variables type). Usage predictors_f = c("landform")
#' @param partition character. Column name with training and validation partition groups.
#' @param predict_part logical. Save predicted abundance for testing data. Default = FALSE
#' @param hold_out_set tibble or data.frame. Optional hold-out dataset, never used during training, with the response and predictor columns. If provided, performance metrics are also calculated on it. Default NULL
#' @param learning_rate numeric. The size of the step taken during the optimization process. Default = 0.01
#' @param weight_decay numeric. The regularization strength: 0 means no penalty, while higher values (e.g. 0.01) apply stronger shrinkage to the weights during training. Default is 0
#' @param optimizer a torch_optimizer_generator. The optimizer to be used in model fitting. Default is torch::optim_adamw.
#' @param loss_function a torch nn_loss. The loss function to be used in model fitting. Default is torch::nn_l1_loss.
#' @param n_epochs numeric. Max number of times the learning algorithm will work through the training set. Default = 10
#' @param batch_size numeric. A batch is a subset of the training set used in a single iteration of the training process. The size of each batch is referred to as the batch size. Default = 32
#' @param custom_architecture a Torch nn_module_generator object or a generate_dnn_architecture output. A neural network architecture to be used instead of the internal default one. Default NULL
#' @param verbose logical. If FALSE, disables all console messages. Default TRUE
#' @param validation_patience numerical. An integer indicating the number of epochs without loss improvement tolerated by the algorithm in the validation process. If the patience limit is exceeded, the training ends. Default 2
#' @param fitting_patience numerical. The same as validation_patience, but in the final model fitting process. Default 5
#' @param learning_monitor logical. If TRUE, the function will return a tibble containing loss values over training epochs. It is useful to create learning/convergence plots.
#'
#' @importFrom dplyr bind_rows bind_cols pull tibble as_tibble group_by summarise across
#' @importFrom luz setup set_opt_hparams fit
#' @importFrom stats sd runif
#' @importFrom torch dataset torch_tensor torch_manual_seed nn_module nn_linear nnf_relu dataloader nn_l1_loss optim_adam
#'
#' @return
#'
#' A list object with:
#' \itemize{
#' \item model: A "luz_module_fitted" object from luz (torch framework). This object can be used to predicting.
#' \item predictors: A tibble with quantitative (c column names) and qualitative (f column names) variables use for modeling.
#' \item performance: Averaged performance metrics (see \code{\link{adm_eval}}).
#' \item performance_part: Performance metrics for each replica and partition.
#' \item predicted_part: Observed and predicted abundance for each test partition.
#' }
#'
#' @export
#'
#' @examples
#' \donttest{
#' if (torch::torch_is_installed()) {
#'   require(dplyr)
#'
#'   # Database with species abundance and x and y coordinates
#'   data("sppabund")
#'
#'   # Extract data for a single species
#'   some_sp <- sppabund %>%
#'     dplyr::filter(species == "Species one") %>%
#'     dplyr::select(-.part2, -.part3)
#'
#'   # Explore reponse variables
#'   some_sp$ind_ha %>% range()
#'   some_sp$ind_ha %>% hist()
#'
#'   # Here we balance number of absences
#'   some_sp <-
#'     balance_dataset(some_sp, response = "ind_ha", absence_ratio = 0.2)
#'
#'   # A small subset keeps this example fast
#'   set.seed(1)
#'   some_sp <- some_sp[sort(sample(nrow(some_sp), 150)), ]
#'
#'   # Generate a architecture
#'   dnn_arch <- generate_dnn_architecture(
#'     number_of_features = 3,
#'     number_of_outputs = 1,
#'     number_of_hidden_layers = 3,
#'     hidden_layers_size = c(4, 8, 4),
#'     batch_norm = FALSE
#'   )
#'
#'   # Fit a NET model
#'   mdnn <- fit_abund_dnn(
#'     data = some_sp,
#'     response = "ind_ha",
#'     predictors = c("bio12", "elevation", "sand"),
#'     predictors_f = NULL,
#'     partition = ".part1",
#'     learning_rate = 0.01,
#'     n_epochs = 3,
#'     batch_size = 32,
#'     validation_patience = 2,
#'     fitting_patience = 5,
#'     custom_architecture = dnn_arch,
#'     verbose = FALSE,
#'     predict_part = TRUE
#'   )
#'
#'   mdnn
#' }
#' }
fit_abund_dnn <-
  function(data,
           response,
           predictors,
           predictors_f = NULL,
           partition,
           hold_out_set = NULL,
           predict_part = FALSE,
           learning_rate = 0.01,
           weight_decay = 0,
           n_epochs = 10,
           batch_size = 32,
           validation_patience = 2,
           fitting_patience = 5,
           optimizer = torch::optim_adamw,
           loss_function = torch::nn_l1_loss,
           custom_architecture = NULL,
           verbose = TRUE,
           learning_monitor = FALSE) {
    . <- self <- model <- mae <- pdisp <- NULL
    # Variables
    if (!is.null(predictors_f)) {
      variables <- dplyr::bind_rows(c(c = predictors, f = predictors_f))
    } else {
      variables <- dplyr::bind_rows(c(c = predictors))
    }

    if (!is.null(predictors_f)) {
      warning("Categorical variables aren't available for DNN and will be ignored.")
      predictors_f <- NULL
      variables <- dplyr::bind_rows(c(c = predictors))
    }

    # Adequate database
    data <- adapt_df(
      data = data,
      predictors = predictors,
      predictors_f = predictors_f,
      response = response,
      partition = partition
    )

    # Adequate hold-out set
    hold_out_set <- check_adapt_holdout_set(
      hold_out_set,
      predictors,
      predictors_f,
      response
    )
    hold_out_evaluation <- !is.null(hold_out_set)

    # create_dataset definition
    create_dataset <- torch::dataset(
      "dataset",
      initialize = function(df, response_variable) {
        self$df <- df[, -which(names(df) == response_variable)]
        self$response_variable <- df[[response_variable]]
      },
      .getitem = function(index) {
        response <- torch::torch_tensor(self$response_variable[index])
        x <- torch::torch_tensor(as.numeric(self$df[index, ]))
        list(x = x, y = response)
      },
      .length = function() {
        length(self$response_variable)
      }
    )

    # architecture setup

    if (!is.null(custom_architecture)) {
      if ("arch" %in% names(custom_architecture)) {
        custom_architecture <- custom_architecture$net
      }
      net <- custom_architecture
    } else {
      net <- torch::nn_module(
        "neural_net",
        initialize = function() {
          self$input <- torch::nn_linear(length(variables), 2 * length(variables))
          self$linear1 <- torch::nn_linear(2 * length(variables), length(variables))
          self$output <- torch::nn_linear(length(variables), 1)
        },
        forward = function(x) {
          x %>%
            self$input() %>%
            torch::nnf_relu() %>%
            self$linear1() %>%
            torch::nnf_relu() %>%
            self$output()
        }
      )
    }

    # Fit models
    if (is.null(partition) || !any(nzchar(partition, keepNA = FALSE))) {
      # TODO check full_model here


      df <- create_dataset(data[, c(predictors, response)], response)
      df_dl <- torch::dataloader(df, batch_size = batch_size, shuffle = TRUE, num_workers = 0)

      suppressMessages(
        full_model <- net %>%
          luz::setup(
            loss = loss_function(),
            optimizer = optimizer
          ) %>%
          luz::set_opt_hparams(
            lr = learning_rate,
            weight_decay = weight_decay
          ) %>%
          luz::fit(df_dl,
            epochs = n_epochs,
            callbacks = luz::luz_callback_early_stopping(
              monitor = "train_loss",
              patience = fitting_patience
            )
          )
      )

      variables <- get_variables(predictors, predictors_f)
      variables <- dplyr::bind_cols(
        data.frame(
          model = "dnn",
          response = response
        ),
        variables
      ) %>% as_tibble()

      result <- list(
        model = full_model,
        predictors = variables,
        metadata = get_metadata(
          "dnn",
          list(
            network = net,
            hyperparameters = list(
              learning_rate = learning_rate,
              weight_decay = weight_decay,
              n_epochs = n_epochs,
              batch_size = batch_size,
              validation_patience = validation_patience,
              fitting_patience = fitting_patience,
              optimizer = optimizer,
              loss_function = loss_function
            )
          )
        )
      )
      return(result)
    } else {
      np <- ncol(data %>% dplyr::select(dplyr::starts_with(partition)))
      p_names <- names(data %>% dplyr::select(dplyr::starts_with(partition)))

      replica_training_lists <- init_training_lists("replica")

      for (h in 1:np) {
        if (verbose) {
          message("Replica number: ", h, "/", np)
        }

        folds <- data %>%
          dplyr::pull(p_names[h]) %>%
          unique() %>%
          sort()

        fold_training_lists <- init_training_lists("fold")
        # eval_partial <- list()
        # pred_test <- list()
        # part_pred <- list()

        if (learning_monitor) {
          monitor <- list()
        } else {
          monitor <- NULL
        }

        for (j in 1:length(folds)) {
          if (verbose) {
            message("-- Partition number ", j, "/", length(folds))
          }

          train_set <- data[data[, p_names[h]] != folds[j], c(predictors, response)] %>%
            create_dataset(response_variable = response)
          test_set <- data[data[, p_names[h]] == folds[j], c(predictors, response)] %>%
            create_dataset(response_variable = response)

          train_dataloader <- torch::dataloader(train_set, batch_size = batch_size, shuffle = TRUE, num_workers = 0)
          test_dataloader <- torch::dataloader(test_set, batch_size = batch_size, shuffle = TRUE, num_workers = 0)


          suppressMessages(
            fitted <- net %>%
              luz::setup(
                loss = loss_function(),
                optimizer = optimizer
              ) %>%
              luz::set_opt_hparams(
                lr = learning_rate,
                weight_decay = weight_decay
              ) %>%
              luz::fit(train_dataloader,
                valid_data = test_dataloader,
                epochs = n_epochs,
                callbacks = luz::luz_callback_early_stopping(patience = validation_patience)
              )
          )

          if (learning_monitor) {
            train_loss <- fitted$records$metrics$train %>% unlist()
            names(train_loss) <- 1:length(train_loss)

            valid_loss <- fitted$records$metrics$valid %>% unlist()
            names(valid_loss) <- 1:length(valid_loss)

            fold_monitor <- list(
              train = train_loss,
              valid = valid_loss
            )

            monitor[[j]] <- fold_monitor
            names(monitor)[[j]] <- paste0("fold-", j)
          }

          pred <- predict(fitted, test_set) %>% as.numeric()

          if (!(sum(is.na(pred)) == length(pred))) {
            pred[is.na(pred)] <- stats::runif(sum(is.na(pred)), min(data[[response]]), max(data[[response]]))
            observed <- test_set$response_variable %>% as.numeric()
          }

          if (hold_out_evaluation) {
            ho_set <- create_dataset(hold_out_set[, c(predictors, response)], response)
            pred_ho <- predict(fitted, ho_set) %>% as.numeric()
            observed_ho <- hold_out_set[[response]]
          } else {
            pred_ho <- observed_ho <- NULL
          }

          fold_training_lists <- fold_perf_register(
            "dnn", folds, j,
            fold_training_lists,
            predict_part,
            hold_out_evaluation,
            pred, pred_ho,
            observed, observed_ho
          )
        }

        # Create final database with parameter performance
        replica_training_lists <- replica_perf_register(
          replica_training_lists, fold_training_lists,
          folds, h, predict_part, hold_out_evaluation
        )
      }

      # fit final model with all data
      df <- create_dataset(data[, c(predictors, response)], response)
      df_dl <- torch::dataloader(df, batch_size = batch_size, shuffle = TRUE, num_workers = 0)

      suppressMessages(
        full_model <- net %>%
          luz::setup(
            loss = loss_function(),
            optimizer = optimizer
          ) %>%
          luz::set_opt_hparams(
            lr = learning_rate,
            weight_decay = weight_decay
          ) %>%
          luz::fit(df_dl,
            epochs = n_epochs,
            callbacks = luz::luz_callback_early_stopping(
              monitor = "train_loss",
              patience = fitting_patience
            )
          )
      )

      if (learning_monitor) {
        train_loss <- full_model$records$metrics$train %>% unlist()
        names(train_loss) <- 1:length(train_loss)

        fold_list <- list(
          train = train_loss
        )

        monitor[[length(monitor) + 1]] <- fold_list

        names(monitor)[[length(monitor)]] <- "final_model"

        monitor <- lapply(names(monitor), function(m) {
          m_df <- dplyr::as_tibble(monitor[[m]])
          m_df$fitted <- m
          m_df
        }) %>% dplyr::bind_rows()

        monitor <- monitor %>%
          dplyr::group_by(fitted) %>%
          dplyr::mutate(epoch = dplyr::row_number()) %>%
          dplyr::ungroup()
      }

      # evaluate full model with hold-out set
      if (hold_out_evaluation) {
        ho_set <- create_dataset(hold_out_set[, c(predictors, response)], response)
        pred <- predict(full_model, ho_set) %>% as.numeric()
        observed <- hold_out_set[[response]]

        hold_out_perf <- adm_eval(obs = observed, pred = pred)
      } else {
        hold_out_perf <- NULL
      }
      # Construct the standard final list to be returned
      data_list <- wrap_final_list(
        "dnn",
        full_model,
        variables,
        response,
        replica_training_lists,
        hold_out_evaluation,
        hold_out_perf,
        predict_part,
        get_metadata(
          "dnn",
          list(
            network = net,
            hyperparameters = list(
              learning_rate = learning_rate,
              weight_decay = weight_decay,
              n_epochs = n_epochs,
              batch_size = batch_size,
              validation_patience = validation_patience,
              fitting_patience = fitting_patience,
              optimizer = optimizer,
              loss_function = loss_function
            )
          )
        )
      )

      return(data_list)
    }
  }
