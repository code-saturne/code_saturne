#ifndef CS_TREE_H
#define CS_TREE_H

/*============================================================================
 * Tree structure used to store data and settings.
 *============================================================================*/

/*
  This file is part of code_saturne, a general-purpose CFD tool.

  Copyright (C) 1998-2026 EDF S.A.

  This program is free software; you can redistribute it and/or modify it under
  the terms of the GNU General Public License as published by the Free Software
  Foundation; either version 2 of the License, or (at your option) any later
  version.

  This program is distributed in the hope that it will be useful, but WITHOUT
  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
  FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
  details.

  You should have received a copy of the GNU General Public License along with
  this program; if not, write to the Free Software Foundation, Inc., 51 Franklin
  Street, Fifth Floor, Boston, MA 02110-1301, USA.
*/

/*----------------------------------------------------------------------------*/

#include "base/cs_defs.h"

/*----------------------------------------------------------------------------
 * Local headers
 *----------------------------------------------------------------------------*/

#include "base/cs_base.h"
#include "base/cs_log.h"

/*============================================================================
 * Macro definitions
 *============================================================================*/

/* Set of bit masks to tune finely the behavior of a node.
   By default node value is assumed to be a string.
 */

#define CS_TREE_NODE_CHAR     (1 << 0)  /* 1: value is a character string */
#define CS_TREE_NODE_INT      (1 << 1)  /* 2: value is an integer */
#define CS_TREE_NODE_REAL     (1 << 2)  /* 4: value is a cs_real_t */
#define CS_TREE_NODE_BOOL     (1 << 3)  /* 8: value is a bool */

#define CS_TREE_NODE_TAG      (1 << 4)  /* 16: node is a tag
                                           (metadata for XML conversion) */

/*============================================================================
 * Type definitions
 *============================================================================*/

namespace cs::tree {

class node {

public:

  /* Member variables
     ---------------- */

  char  *name;   /* name of the node */
  char  *desc;   /* null or short description/help about this node */
  int    flag;   /* metadata used to specify the node behavior */

  void  *value;  /* value related to this node. Cast on-the-fly */
  int    size;   /* size > 1 if it is an array */

  /* Pointers to other nodes to allow an easy navigation among the tree */

  node  *parent;    /* Pointer to the parent node or null if root */
  node  *children;  /* Pointer to the first child or null */
  node  *prev;      /* Pointer to a previous node sharing the same
                       parent or null if this is the first child */
  node  *next;      /* Pointer to a next node sharing the same parent
                       or null if there is no next node */

private:

  /* Prevent use of some non-relevant operators */
  void * operator new[] (size_t);

public:

  /* Custom new and delete operators
     ------------------------------- */

  void *
  operator new
  (
    std::size_t  size,
#if    !defined(CS_AOCC_BUILTIN_WORKAROUND) \
    && !defined(HAVE_AOCC_BUILTIN_WORKAROUND)
    const char *file_name   = CS_CALLER_FILE(), /*!<[in] Caller file (for log) */
    const int   line_number = CS_CALLER_LINE()  /*!<[in] Caller line (for log) */
#else
    const char *file_name   = __FILE__, /*!<[in] Caller file (for log) */
    const int   line_number = __LINE__  /*!<[in] Caller line (for log) */
#endif
  );

  void
  operator delete(void *ptr);

  void
  operator delete
  (
    void        *ptr,
    const char  *file_name,
    const int    line_number
  );

  /* Constructors and destructor
     --------------------------- */

  node(const char *name = nullptr);

  ~node();

  /* Prevent copy and assignment */

  node(const node &) = delete;
  node &operator=(const node &) = delete;

  /* Public member functions
     ----------------------- */

  void
  dump
  (
    cs_log_t  log = CS_LOG_DEFAULT,
    int       depth = 0
  ) const;

  int
  get_sub_count
  (
    const char *sub_path
  ) const;

  int
  get_sub_count_simple
  (
    const char *sub_name
  ) const;

  node *
  find_node
  (
    const char *sub_path
  );

  const node *
  find_node
  (
    const char *sub_path
  ) const;

  node *
  get_node
  (
    const char *path
  );

  const node *
  get_node
  (
    const char *path
  ) const;

  int
  get_node_count
  (
    const char *path
  ) const;

  void
  set_name
  (
    const char *name
  );

  node *
  get_child
  (
    const char *name
  );

  const node *
  get_child
  (
    const char *name
  ) const;

  node *
  get_next_of_name();

  const node *
  get_next_of_name() const;

  const char *
  get_tag
  (
    const char *tag
  );

  void
  set_tag
  (
    const char *tag,
    const char *tag_str
  );

  const char *
  get_value_str();

  void
  set_value_str
  (
    const char *val
  );

  const bool *
  get_values_bool();

  void
  set_values_bool
  (
    int         n,
    const bool *val
  );

  void
  set_value_bool
  (
    bool val
  )
  {
    set_values_bool(1, &val);
  }

  const int *
  get_values_int();

  void
  set_values_int
  (
    int         n,
    const int  *val
  );

  void
  set_value_int
  (
    int val
  )
  {
    set_values_int(1, &val);
  }

  const cs_real_t *
  get_values_real();

  void
  set_values_real
  (
    int              n,
    const cs_real_t *val
  );

  void
  set_value_real
  (
    cs_real_t val
  )
  {
    set_values_real(1, &val);
  }

  const char *
  get_child_value_str
  (
    const char *child_name
  );

  const bool *
  get_child_values_bool
  (
    const char *child_name
  );

  const int *
  get_child_values_int
  (
    const char *child_name
  );

  const cs_real_t *
  get_child_values_real
  (
    const char *child_name
  );

  node *
  get_sibling_with_tag
  (
    const char *tag,
    const char *tag_value
  );

  node *
  add_node
  (
    const char *path
  );

  node *
  get_node_with_tag
  (
    const char *path,
    const char *tag,
    const char *tag_value
  )
  {
    node *_node = this->get_node(path);
    if (_node != nullptr)
      _node = _node->get_sibling_with_tag(tag, tag_value);

    return _node;
  }

  node *
  get_or_add_node
  (
    const char *path
  );

  node *
  add_child
  (
    const char *name
  );

  node *
  add_child_str
  (
    const char *child_name,
    const char *val_str
  )
  {
    node *child = this->add_child(child_name);
    child->set_value_str(val_str);

    return child;
  }

  node *
  add_child_bool
  (
    const char *child_name,
    bool        val
  )
  {
    node *child = this->add_child(child_name);
    child->set_value_bool(val);

    return child;
  }

  node *
  add_child_int
  (
    const char *child_name,
    int         val
  )
  {
    node *child = this->add_child(child_name);
    child->set_value_int(val);

    return child;
  }

  node *
  add_child_real
  (
    const char *child_name,
    cs_real_t   val
  )
  {
    node *child = this->add_child(child_name);
    child->set_value_real(val);

    return child;
  }

  node *
  add_sibling
  (
    const char *name
  );

  node *
  find_node_simple
  (
    const char *name
  );

  const node *
  find_node_simple
  (
    const char *name
  ) const;

  int
  get_sub_node_count
  (
    const char *sub_path
  ) const
  {
    return get_sub_count(sub_path);
  }

  int
  get_sub_node_count_simple
  (
    const char *sub_name
  ) const
  {
    return get_sub_count_simple(sub_name);
  }

};

} /* namespace cs::tree */

using cs_tree_node_t = cs::tree::node;

/*============================================================================
 * Public function prototypes
 *============================================================================*/

namespace cs::tree {

/*----------------------------------------------------------------------------*/
/*
 * \brief  Return a child node with a given name.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node  pointer to the given node, or null
 * \param[in]  name  name of child node
 *
 * \return child node if found, or null
 */
/*----------------------------------------------------------------------------*/

inline node *
get_child(node        *node,
          const char  *name)
{
  return (node != nullptr) ? node->get_child(name) : nullptr;
}

inline const node *
get_child(const node  *node,
          const char  *name)
{
  return (node != nullptr) ? node->get_child(name) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Return the next sibling node with the same name (type)
 *         as a given node.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node  pointer to the starting node, or null
 *
 * \return pointer to next sibling node with same name, or null
 */
/*----------------------------------------------------------------------------*/

inline node *
get_next_of_name(node *node)
{
  return (node != nullptr) ? node->get_next_of_name() : nullptr;
}

inline const node *
get_next_of_name(const node *node)
{
  return (node != nullptr) ? node->get_next_of_name() : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Search for a child node (used as a tag) with a given name,
 *         and return its associated string value.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node  pointer to the given node, or null
 * \param[in]  tag   name of child node used as tag
 *
 * \return string value associated to tag if found, or null
 */
/*----------------------------------------------------------------------------*/

inline const char *
get_tag(node        *node,
        const char  *tag)
{
  return (node != nullptr) ? node->get_tag(tag) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Return a character string value associated to a node if present.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node  pointer to a node to access, or null
 *
 * \return  associated string, or null
 */
/*----------------------------------------------------------------------------*/

inline const char *
get_value_str(node *node)
{
  return (node != nullptr) ? node->get_value_str() : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Return array of boolean values associated to a node if present.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node  pointer to a node to access, or null
 *
 * \return  pointer to associated values, or null
 */
/*----------------------------------------------------------------------------*/

inline const bool *
get_values_bool(node *node)
{
  return (node != nullptr) ? node->get_values_bool() : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Return an array of integer values associated to a node if present.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node  pointer to a node to access, or null
 *
 * \return  pointer to associated array, or null
 */
/*----------------------------------------------------------------------------*/

inline const int *
get_values_int(node *node)
{
  return (node != nullptr) ? node->get_values_int() : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Return an array of real values associated to a node if present.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node  pointer to a node to access, or null
 *
 * \return  pointer to associated array, or null
 */
/*----------------------------------------------------------------------------*/

inline const cs_real_t *
get_values_real(node *node)
{
  return (node != nullptr) ? node->get_values_real() : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Return a string value associated to a child node if present.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node        pointer to a node to access, or null
 * \param[in]  child_name  name of child node
 *
 * \return  pointer to associated values, or null
 */
/*----------------------------------------------------------------------------*/

inline const char *
get_child_value_str(node        *node,
                    const char  *child_name)
{
  return (node != nullptr) ? node->get_child_value_str(child_name) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Return array of boolean values associated to a child node if present.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node        pointer to a node to access, or null
 * \param[in]  child_name  name of child node
 *
 * \return  pointer to associated values, or null
 */
/*----------------------------------------------------------------------------*/

inline const bool *
get_child_values_bool(node        *node,
                      const char  *child_name)
{
  return (node != nullptr) ? node->get_child_values_bool(child_name)
                           : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Return an array of integer values associated to a child node
 *         if present.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node        pointer to a node to access, or null
 * \param[in]  child_name  name of child node
 *
 * \return  pointer to associated array, or null
 */
/*----------------------------------------------------------------------------*/

inline const int *
get_child_values_int(node        *node,
                     const char  *child_name)
{
  return (node != nullptr) ? node->get_child_values_int(child_name) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Return an array of real values associated to a child node if present.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node        pointer to a node to access, or null
 * \param[in]  child_name  name of child node
 *
 * \return  pointer to associated array, or null
 */
/*----------------------------------------------------------------------------*/

inline const cs_real_t *
get_child_values_real(node        *node,
                      const char  *child_name)
{
  return (node != nullptr) ? node->get_child_values_real(child_name) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Retrieve the pointer to a node with a child having a given
 *         (character string) tag value.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node       pointer to the starting node, or null
 * \param[in]  tag        name of the required "tag" child
 * \param[in]  tag_value  value of the required "tag" child
 *
 * \return  pointer to the node, or null if not found
 */
/*----------------------------------------------------------------------------*/

inline node *
get_sibling_with_tag(node        *node,
                     const char  *tag,
                     const char  *tag_value)
{
  return (node != nullptr) ? node->get_sibling_with_tag(tag, tag_value)
                           : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Add a node to a tree.
 *
 * \param[in, out]  node  pointer to the node where we start searching
 * \param[in]       path  string describing the path access
 *
 * \return  pointer to the new node
 */
/*----------------------------------------------------------------------------*/
/*
 * \brief  Add a node to a tree.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in, out]  node  pointer to the node where we start searching
 * \param[in]       path  string describing the path access
 *
 * \return  pointer to the new node
 */
/*----------------------------------------------------------------------------*/

inline node *
add_node(node        *node,
         const char  *path)
{
  return (node != nullptr) ? node->add_node(path) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Retrieve the pointer to a node matching a given path.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node  pointer to the node where we start searching
 * \param[in]  path  string describing the path access
 *
 * \return  pointer to the node, or null if not found
 */
/*----------------------------------------------------------------------------*/

inline node *
get_node(node        *node,
         const char  *path)
{
  return (node != nullptr) ? node->get_node(path) : nullptr;
}

inline const node *
get_node(const node  *node,
         const char  *path)
{
  return (node != nullptr) ? node->get_node(path) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Count number of nodes sharing a given path.
 *
 * Safe to call with a null node pointer (returns 0).
 *
 * \param[in]  node  pointer to the node where we start searching
 * \param[in]  path  string describing the path access
 *
 * \return  number of nodes sharing path
 */
/*----------------------------------------------------------------------------*/

inline int
get_node_count(const node  *node,
               const char  *path)
{
  return (node != nullptr) ? node->get_node_count(path) : 0;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Retrieve the pointer to a node with a child having a given
 *         (character string) tag value.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node       pointer to the node where we start searching
 * \param[in]  path       string describing the path access
 * \param[in]  tag        name of the required "tag" child
 * \param[in]  tag_value  value of the required "tag" child
 *
 * \return  pointer to the node, or null if not found
 */
/*----------------------------------------------------------------------------*/

inline node *
get_node_with_tag(node        *node,
                  const char  *path,
                  const char  *tag,
                  const char  *tag_value)
{
  return (node != nullptr)
    ? node->get_node_with_tag(path, tag, tag_value)
    : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Retrieve the pointer to a node, adding it if not present.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  node  pointer to the node where we start searching
 * \param[in]  path  string describing the path access
 *
 * \return  pointer to the node, or null if not found
 */
/*----------------------------------------------------------------------------*/

inline node *
get_or_add_node(node        *node,
                const char  *path)
{
  return (node != nullptr) ? node->get_or_add_node(path) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Create and add a node in a tree below the given node.
 *
 * \param[in, out]  parent  pointer to the parent node
 * \param[in]       name    name of the node to add
 *
 * \return  pointer to the new node in the tree structure
 */
/*----------------------------------------------------------------------------*/

inline node *
add_child(node        *parent,
          const char  *name)
{
  if (parent == nullptr) {
    node *n = new node(name);
    n->parent = nullptr;
    n->prev = n->next = nullptr;
    return n;
  }
  return parent->add_child(name);
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Create and add a string-valued node in a tree below the given node.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in, out]  parent   pointer to the parent node
 * \param[in]       name     name of the node to add
 * \param[in]       val_str  value to assign
 *
 * \return pointer to the new node in the tree structure
 */
/*----------------------------------------------------------------------------*/

inline node *
add_child_str(node        *parent,
              const char  *name,
              const char  *val_str)
{
  return (parent != nullptr) ? parent->add_child_str(name, val_str) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Create and add a boolean-valued node in a tree below the given node.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in, out]  parent  pointer to the parent node
 * \param[in]       name    name of the node to add
 * \param[in]       val     value to assign
 *
 * \return  pointer to the new node in the tree structure
 */
/*----------------------------------------------------------------------------*/

inline node *
add_child_bool(node        *parent,
               const char  *name,
               bool         val)
{
  return (parent != nullptr) ? parent->add_child_bool(name, val) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Create and add an integer-valued node in a tree below the given node.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in, out]  parent  pointer to the parent node
 * \param[in]       name    name of the node to add
 *
 * \return  pointer to the new node in the tree structure
 */
/*----------------------------------------------------------------------------*/

inline node *
add_child_int(node        *parent,
              const char  *name,
              int          val)
{
  return (parent != nullptr) ? parent->add_child_int(name, val) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Create and add an real-valued node in a tree below the given node.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in, out]  parent  pointer to the parent node
 * \param[in]       name    name of the node to add
 * \param[in]       val     value to assign
 *
 * \return  pointer to the new node in the tree structure
 */
/*----------------------------------------------------------------------------*/

inline node *
add_child_real(node        *parent,
               const char  *name,
               cs_real_t    val)
{
  return (parent != nullptr) ? parent->add_child_real(name, val) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Create and add a node in a tree at the right of the given node.
 *
 * \param[in, out]  sibling  pointer to the sibling node to handle
 * \param[in]       name     name of the node to add
 *
 * \return  pointer to the new node in the tree structure
 */
/*----------------------------------------------------------------------------*/

inline node *
add_sibling(node        *sibling,
            const char  *name)
{
  if (sibling == nullptr) {
    node *n = new node(name);
    n->parent = nullptr;
    n->prev = n->next = nullptr;
    return n;
  }
  return sibling->add_sibling(name);
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Retrieve the pointer to a node matching a given sub-path.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  root      pointer to the root node where we start searching
 * \param[in]  sub_path  string describing the path access
 *
 * \return  pointer to the first matching node, or null if not found
 */
/*----------------------------------------------------------------------------*/

inline node *
find_node(node        *root,
          const char  *sub_path)
{
  return (root != nullptr) ? root->find_node(sub_path) : nullptr;
}

inline const node *
find_node(const node  *root,
          const char  *sub_path)
{
  return (root != nullptr) ? root->find_node(sub_path) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Retrieve the pointer to the next node matching a given sub-path
 *         and following a given node in a depth-first order.
 *
 * \param[in]  root      pointer to the root node where we start searching
 * \param[in]  current   pointer to the current node
 * \param[in]  sub_path  string describing the path access
 *
 * \return  pointer to the next matching node, or null if not found
 */
/*----------------------------------------------------------------------------*/

node *
find_node_next(node        *root,
               node        *current,
               const char  *sub_path);

/*----------------------------------------------------------------------------*/
/*
 * \brief  Retrieve the pointer to a node's descendants matching a given name.
 *
 * Safe to call with a null node pointer (returns null).
 *
 * \param[in]  root  pointer to the root node where we start searching
 * \param[in]  name  node name searched for
 *
 * \return  pointer to the first matching node, or null if not found
 */
/*----------------------------------------------------------------------------*/

inline node *
find_node_simple(node        *root,
                 const char  *name)
{
  return (root != nullptr) ? root->find_node_simple(name) : nullptr;
}

inline const node *
find_node_simple(const node  *root,
                 const char  *name)
{
  return (root != nullptr) ? root->find_node_simple(name) : nullptr;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Retrieve the pointer to the next node with a given name
 *         and following a given node in a depth-first order.
 *
 * \param[in]  root     pointer to the root node where we start searching
 * \param[in]  current  pointer to the current node
 * \param[in]  name     node name searched for
 *
 * \return  pointer to the next matching node, or null if not found
 */
/*----------------------------------------------------------------------------*/

node *
find_node_next_simple(node        *root,
                      node        *current,
                      const char  *name);

/*----------------------------------------------------------------------------*/
/*
 * \brief  Count a node's descendants matching a given sub-path.
 *
 * Safe to call with a null node pointer (returns 0).
 *
 * \param[in]  root      pointer to the root node where we start searching
 * \param[in]  sub_path  string describing the path access
 *
 * \return  number of matching nodes
 */
/*----------------------------------------------------------------------------*/

inline int
get_sub_node_count(const node  *root,
                   const char  *sub_path)
{
  return (root != nullptr) ? root->get_sub_node_count(sub_path) : 0;
}

/*----------------------------------------------------------------------------*/
/*
 * \brief  Count a node's descendants with a given name.
 *
 * Safe to call with a null node pointer (returns 0).
 *
 * \param[in]  root  pointer to the root node where we start searching
 * \param[in]  name  node name searched for
 *
 * \return  number of matching nodes
 */
/*----------------------------------------------------------------------------*/

inline int
get_sub_node_count_simple(const node  *root,
                          const char  *name)
{
  return (root != nullptr) ? root->get_sub_node_count_simple(name) : 0;
}

} /* namespace cs::tree */

/*============================================================================
 * Legacy compatibility wrappers
 *============================================================================*/

[[deprecated("Use new cs::tree::node instead")]]
inline cs::tree::node *
cs_tree_node_create(const char *name)
{
  return new cs::tree::node(name);
}

[[deprecated("Use delete instead")]]
inline void
cs_tree_node_free(cs::tree::node **pnode)
{
  if (pnode != nullptr && *pnode != nullptr) {
    delete *pnode;
    *pnode = nullptr;
  }
}

[[deprecated("Use node->set_name(name) instead")]]
inline void
cs_tree_node_set_name(cs::tree::node  *node,
                      const char      *name)
{
  if (node != nullptr)
    node->set_name(name);
}

inline cs::tree::node *
cs_tree_node_get_child(cs::tree::node  *node,
                       const char      *name)
{
  return cs::tree::get_child(node, name);
}

inline const cs::tree::node *
cs_tree_node_get_child(const cs::tree::node  *node,
                       const char            *name)
{
  return cs::tree::get_child(node, name);
}

inline cs::tree::node *
cs_tree_node_get_next_of_name(cs::tree::node *node)
{
  return cs::tree::get_next_of_name(node);
}

inline const cs::tree::node *
cs_tree_node_get_next_of_name(const cs::tree::node *node)
{
  return cs::tree::get_next_of_name(node);
}

inline const char *
cs_tree_node_get_tag(cs::tree::node  *node,
                     const char      *tag)
{
  return cs::tree::get_tag(node, tag);
}

[[deprecated("Use node->set_tag(tag, tag_str) instead")]]
inline void
cs_tree_node_set_tag(cs::tree::node  *node,
                     const char      *tag,
                     const char      *tag_str)
{
  if (node != nullptr)
    node->set_tag(tag, tag_str);
}

inline const char *
cs_tree_node_get_value_str(cs::tree::node *node)
{
  return cs::tree::get_value_str(node);
}

[[deprecated("Use node->set_value_str(val) instead")]]
inline void
cs_tree_node_set_value_str(cs::tree::node  *node,
                           const char      *val)
{
  if (node != nullptr)
    node->set_value_str(val);
}

inline const bool *
cs_tree_node_get_values_bool(cs::tree::node *node)
{
  return cs::tree::get_values_bool(node);
}

[[deprecated("Use node->set_values_bool(n, val) instead")]]
inline void
cs_tree_node_set_values_bool(cs::tree::node  *node,
                             int              n,
                             const bool      *val)
{
  if (node != nullptr)
    node->set_values_bool(n, val);
}

[[deprecated("Use node->set_value_bool(val) instead")]]
inline void
cs_tree_node_set_value_bool(cs::tree::node  *node,
                            bool             val)
{
  if (node != nullptr)
    node->set_value_bool(val);
}

inline const int *
cs_tree_node_get_values_int(cs::tree::node *node)
{
  return cs::tree::get_values_int(node);
}

[[deprecated("Use node->set_values_int(n, val) instead")]]
inline void
cs_tree_node_set_values_int(cs::tree::node  *node,
                            int              n,
                            const int       *val)
{
  if (node != nullptr)
    node->set_values_int(n, val);
}

[[deprecated("Use node->set_value_int(val) instead")]]
inline void
cs_tree_node_set_value_int(cs::tree::node  *node,
                           int              val)
{
  if (node != nullptr)
    node->set_value_int(val);
}

inline const cs_real_t *
cs_tree_node_get_values_real(cs::tree::node *node)
{
  return cs::tree::get_values_real(node);
}

[[deprecated("Use node->set_values_real(n, val) instead")]]
inline void
cs_tree_node_set_values_real(cs::tree::node   *node,
                             int               n,
                             const cs_real_t  *val)
{
  if (node != nullptr)
    node->set_values_real(n, val);
}

[[deprecated("Use node->set_value_real(val) instead")]]
inline void
cs_tree_node_set_value_real(cs::tree::node  *node,
                            cs_real_t        val)
{
  if (node != nullptr)
    node->set_value_real(val);
}

inline const char *
cs_tree_node_get_child_value_str(cs::tree::node  *node,
                                 const char      *child_name)
{
  return cs::tree::get_child_value_str(node, child_name);
}

inline const bool *
cs_tree_node_get_child_values_bool(cs::tree::node  *node,
                                   const char      *child_name)
{
  return cs::tree::get_child_values_bool(node, child_name);
}

inline const int *
cs_tree_node_get_child_values_int(cs::tree::node  *node,
                                  const char      *child_name)
{
  return cs::tree::get_child_values_int(node, child_name);
}

inline const cs_real_t *
cs_tree_node_get_child_values_real(cs::tree::node  *node,
                                   const char      *child_name)
{
  return cs::tree::get_child_values_real(node, child_name);
}

inline cs::tree::node *
cs_tree_node_get_sibling_with_tag(cs::tree::node  *node,
                                  const char      *tag,
                                  const char      *tag_value)
{
  return cs::tree::get_sibling_with_tag(node, tag, tag_value);
}

inline cs::tree::node *
cs_tree_add_node(cs::tree::node  *node,
                 const char      *path)
{
  return cs::tree::add_node(node, path);
}

inline cs::tree::node *
cs_tree_get_node(cs::tree::node  *node,
                 const char      *path)
{
  return cs::tree::get_node(node, path);
}

inline const cs::tree::node *
cs_tree_get_node(const cs::tree::node  *node,
                 const char            *path)
{
  return cs::tree::get_node(node, path);
}

inline int
cs_tree_get_node_count(const cs::tree::node  *node,
                       const char            *path)
{
  return cs::tree::get_node_count(node, path);
}

inline cs::tree::node *
cs_tree_get_node_with_tag(cs::tree::node  *node,
                          const char      *path,
                          const char      *tag,
                          const char      *tag_value)
{
  return cs::tree::get_node_with_tag(node, path, tag, tag_value);
}

inline cs::tree::node *
cs_tree_get_or_add_node(cs::tree::node  *node,
                        const char      *path)
{
  return cs::tree::get_or_add_node(node, path);
}

inline cs::tree::node *
cs_tree_add_child(cs::tree::node  *parent,
                  const char      *name)
{
  return cs::tree::add_child(parent, name);
}

inline cs::tree::node *
cs_tree_add_child_str(cs::tree::node  *parent,
                      const char      *name,
                      const char      *val_str)
{
  return cs::tree::add_child_str(parent, name, val_str);
}

inline cs::tree::node *
cs_tree_add_child_bool(cs::tree::node  *parent,
                       const char      *name,
                       bool             val)
{
  return cs::tree::add_child_bool(parent, name, val);
}

inline cs::tree::node *
cs_tree_add_child_int(cs::tree::node  *parent,
                      const char      *name,
                      int              val)
{
  return cs::tree::add_child_int(parent, name, val);
}

inline cs::tree::node *
cs_tree_add_child_real(cs::tree::node  *parent,
                       const char      *name,
                       cs_real_t        val)
{
  return cs::tree::add_child_real(parent, name, val);
}

inline cs::tree::node *
cs_tree_add_sibling(cs::tree::node  *sibling,
                    const char      *name)
{
  return cs::tree::add_sibling(sibling, name);
}

inline cs::tree::node *
cs_tree_find_node(cs::tree::node  *root,
                  const char      *sub_path)
{
  return cs::tree::find_node(root, sub_path);
}

inline const cs::tree::node *
cs_tree_find_node(const cs::tree::node  *root,
                  const char            *sub_path)
{
  return cs::tree::find_node(root, sub_path);
}

inline cs::tree::node *
cs_tree_find_node_next(cs::tree::node  *root,
                       cs::tree::node  *current,
                       const char      *sub_path)
{
  return cs::tree::find_node_next(root, current, sub_path);
}

inline cs::tree::node *
cs_tree_find_node_simple(cs::tree::node  *root,
                         const char      *name)
{
  return cs::tree::find_node_simple(root, name);
}

inline cs::tree::node *
cs_tree_find_node_next_simple(cs::tree::node  *root,
                              cs::tree::node  *current,
                              const char      *name)
{
  return cs::tree::find_node_next_simple(root, current, name);
}

inline int
cs_tree_get_sub_node_count(const cs::tree::node  *root,
                           const char            *sub_path)
{
  return cs::tree::get_sub_node_count(root, sub_path);
}

inline int
cs_tree_get_sub_node_count_simple(const cs::tree::node  *root,
                                  const char            *name)
{
  return cs::tree::get_sub_node_count_simple(root, name);
}

/*----------------------------------------------------------------------------*/

#endif /* CS_TREE_H */
