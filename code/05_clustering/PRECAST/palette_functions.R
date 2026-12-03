# Resolve colors per raw cluster, so repeated biological labels remain distinct.
make_PRECAST_palette <- function(annotations, cpList) {
    stopifnot(length(annotations) > 0L, !is.null(names(annotations)),
              !anyNA(annotations), !anyDuplicated(names(annotations)))
    canonical <- function(label) {
        parts <- trimws(strsplit(label,"/",fixed=TRUE)[[1L]])
        parts <- vapply(parts,function(x) {
            if (!grepl("^L[0-9]+(\\.[0-9]+)*$",x)) return(x)
            layers <- sort(unique(as.integer(strsplit(sub("^L","",x),".",fixed=TRUE)[[1L]])))
            paste0("L",paste(layers,collapse="."))
        },character(1))
        paste(sort(unique(parts)),collapse="/")
    }
    keys <- vapply(as.character(annotations),canonical,character(1))
    mix <- function(colors) {
        rgb <- t(grDevices::col2rgb(colors))/255
        lab <- grDevices::convertColor(rgb,from="sRGB",to="Lab",scale.in=1)
        mixed <- grDevices::convertColor(matrix(colMeans(lab),nrow=1),from="Lab",to="sRGB",scale.out=1,clip=TRUE)
        grDevices::rgb(mixed[1,1],mixed[1,2],mixed[1,3])
    }
    tint <- function(color,target,weight) {
        rgb <- grDevices::col2rgb(c(color,target))/255
        mixed <- rgb[,1]*(1-weight)+rgb[,2]*weight
        grDevices::rgb(mixed[[1L]],mixed[[2L]],mixed[[3L]])
    }
    lookup <- function(label,variant) {
        preferred <- if (variant == 'bright') c('smoothed.bright','dlpfc.bright','low.res.bright','transfer.bright') else
            c('smoothed.light','dlpfc.light','low.res.light','transfer.light')
        other <- setdiff(grep(paste0('[.]',variant,'$'),names(cpList),value=TRUE),preferred)
        ## Prefer exact matches across palettes before considering aliases.
        aliases <- list(Mng=c('Micro.Vasc','M.V'),GABA=c('Inhb','Inb'),WM=c('Oligo','Olg'),
                        'WM.1'=c('WM','Oligo','Olg'),'WM.2'=c('WM','Oligo','Olg'))
        for (key in c(label,aliases[[label]])) {
            for (palette in c(preferred,other)) {
                values <- cpList[[palette]]
                if (!is.null(values) && key %in% names(values) && !is.na(values[[key]])) {
                    return(unname(values[[key]]))
                }
            }
        }
        NULL
    }
    resolve <- function(label,variant) {
        color <- lookup(label,variant)
        if (!is.null(color)) return(color)
        if (label == 'low UMI') return(if (variant=='bright') '#808080' else '#BEBEBE')
        parts <- strsplit(label,'/',fixed=TRUE)[[1L]]
        if (length(parts)>1L) return(mix(vapply(parts,resolve,character(1),variant=variant)))
        if (grepl('^L[0-9]+(\\.[0-9]+)+$',label)) {
            layers <- paste0('L',strsplit(sub('^L','',label),'.',fixed=TRUE)[[1L]])
            return(mix(vapply(layers,resolve,character(1),variant=variant)))
        }
        if (variant=='light') return(tint(resolve(label,'bright'),'white',.4))
        stop('No palette color or known components for PRECAST annotation: ',label)
    }
    colors <- setNames(rep(NA_character_,length(annotations)),names(annotations))
    for (key in sort(unique(keys))) {
        ids <- which(keys==key)
        ## Stable assignment within each repeated label, independent of task order.
        ids <- ids[order(as.integer(sub('^prc','',names(annotations)[ids])))]
        bright <- resolve(key,'bright');light <- resolve(key,'light')
        if (identical(toupper(light),toupper(bright))) light <- tint(bright,'white',.4)
        candidates <- c(bright,light)
        if (length(ids)>2L) {
            candidates <- c(candidates,vapply(seq_len(length(ids)-2L),function(i) {
                tint(bright,if (i%%2L) 'black' else 'white',.15+.6*i/(length(ids)-1L))
            },character(1)))
        }
        for (i in seq_along(ids)) {
            color <- candidates[[i]]
            if (toupper(color) %in% toupper(colors[!is.na(colors)]) &&
                !toupper(light) %in% toupper(colors[!is.na(colors)])) color <- light
            attempt <- 0L
            while (toupper(color) %in% toupper(colors[!is.na(colors)])) {
                attempt <- attempt+1L
                if (attempt>100L) stop('Unable to derive distinct PRECAST colors.')
                color <- tint(candidates[[i]],if (attempt%%2L) 'white' else 'black',attempt/110)
            }
            colors[[ids[[i]]]] <- toupper(grDevices::rgb(t(grDevices::col2rgb(color)),maxColorValue=255))
        }
    }
    colors
}
